/*
 The record of one integration step, and the matrix the step adjoint solves
 against.

 A step is the map (x, t, h, theta) -> (x_out, xerr), where x, t and h are the
 inputs produced by an earlier step. The forward run stores them per accepted
 step; the adjoint of that map is defined in cppde_adjoint_step.hpp.

 The controller is not differentiated: the step size is read from the checkpoint
 and the grid is a constant (Bock's internal numerical differentiation, see
 "Internal numerical differentiation" in
 https://dmodverse.github.io/cppDE/articles/methods-reverse-checks.html).

 Acceptance, order, iteration and rebuild counts are piecewise constant and
 remain control decisions; the smooth part within one control path is differentiated.

 Copyright (C) 2026 Simon Beyer
 */

#ifndef CPPDE_REVERSE_STEP_HPP
#define CPPDE_REVERSE_STEP_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <type_traits>
#include <vector>

#include <cppde/cppde_ad_traits.hpp>
#include <cppde/cppde_lu.hpp>
#include <cppde/cppde_multistepper.hpp>
#include <cppde/cppde_profiler.hpp>
#include <cppde/cppde_rosenbrock4.hpp>
#include <cppde/cppde_tsit5.hpp>

namespace cppde {
namespace reverse {

// ============================================================================
//  step_checkpoint<Stepper, T>
//
//  Declared, never defined: every stepper family supplies a specialization. The contract:
//
//    std::size_t n() const     states in the step-start state
//    double t, dt              start time and step size chosen by the controller
//    const T* start_state()    the state the step begins from, flat
//
//    capture(const Stepper&, const std::vector<Value>& x, double t, double dt)
//        Reads the live forward stepper, in the scalar type T of the store.
//
//    apply_tail(St&, RSys&) const
//        The operations of the controller on the state passed between the
//        acceptance of this step and that of the next, replayed from the record of
//        the forward run rather than decided again. The system is an argument because one of
//        those operations, the order-1 restart, reseeds the history from the
//        right-hand side. A one-step method has no tail: it passes on the state.
//
//  The multistepper passes on the Nordsieck carry and not the state alone,
//  which is the difference between the two families here.
// ============================================================================

template<class Stepper, class T> struct step_checkpoint;

// Whether the state passed on must be read before the step rather than after it. This
// holds for the multistepper, whose history the step mutates in place.
template<class S, class = void> struct has_step_snapshot : std::false_type {};
template<class S>
struct has_step_snapshot<S, std::void_t<decltype(std::declval<S&>().set_step_snapshot(
    std::declval<typename S::step_snapshot>()))>
> : std::true_type {};

// ----------------------------------------------------------------------------
//  tsit5: an explicit one-step method keeps nothing across a step boundary.
//
//  FSAL is an optimization, not a dependence: the recycled k1 is f(x, t) at the
//  checkpointed x, so the replay recomputes it bit for bit and k7 is not stored.
// ----------------------------------------------------------------------------

template<class Stepper, class T>
struct onestep_checkpoint {
  using scalar_type  = T;
  using stepper_type = Stepper;

  std::vector<T> x;         // step-start state
  double         t  = 0.0;
  double         dt = 0.0;

  std::size_t n() const { return x.size(); }

  // The start state of the step, the only quantity a one-step method passes on
  // between steps. Flat, so that both families provide the same interface.
  const T* start_state() const { return x.data(); }

  template<class Value>
  void capture(const stepper_type& /*st*/, const std::vector<Value>& x_in,
               double t_in, double dt_in, int /*slots*/ = -1)
  {
    x.resize(x_in.size());
    for (std::size_t i = 0; i < x_in.size(); ++i)
      x[i] = ad_traits::store_as<T>(x_in[i]);
    t  = t_in;
    dt = dt_in;
  }

};

template<class Value, class T>
struct step_checkpoint<cppde::tsit5<Value>, T>
  : onestep_checkpoint<cppde::tsit5<Value>, T> {};

// ----------------------------------------------------------------------------
//  rosenbrock4: also a one-step method, with the same checkpoint. The stages are linear
//  solves rather than explicit combinations, and the replay recomputes each stage
//  value on the factorization used by the sweep, so none of them is stored.
// ----------------------------------------------------------------------------

template<class Value, class JacobianPattern, class T>
struct step_checkpoint<cppde::rosenbrock4<Value, JacobianPattern>, T>
  : onestep_checkpoint<cppde::rosenbrock4<Value, JacobianPattern>, T> {};

// ----------------------------------------------------------------------------
//  multistepper: the Nordsieck carry passes from step to step, not the state alone.
//
//  The forward run records that history, the scalars that define the meaning of the
//  history, the final state of the corrector and the corrector iterations. The
//  tail is determined by the controller: the rank-1 Nordsieck update, the chosen
//  order and the applied rescale, all replayed from the recorded decisions rather
//  than recomputed, since those are control decisions.
// ----------------------------------------------------------------------------

template<multistep_method Method, class Value, class JacobianPattern, class T>
struct step_checkpoint<cppde::multistepper<Method, Value, JacobianPattern>, T> {
  using scalar_type  = T;
  using stepper_type = cppde::multistepper<Method, Value, JacobianPattern>;
  using carry_type   = typename stepper_type::carry;

  static constexpr int max_order = stepper_type::max_order;

  carry_type     carry;
  std::vector<T> zn;       // (carry.q + 1) slots of n_states, slot-major
  std::vector<T> y;        // the state the corrector converged to
  std::size_t    n_states = 0;
  double         t  = 0.0;
  double         dt = 0.0;
  int            q_next = 1;    // order the controller picked for the next step
  double         eta    = 1.0;  // and the rescale it applied

  // The operations of the controller on the history between the acceptance of this
  // step and that of the next: the tail of this step, and every rejected attempt of
  // the next step. A rejected attempt rescales the history the accepted one is then
  // entered with, so without this record the reverse chain would pass the next step
  // a Nordsieck carry at the wrong scale: right value, wrong gradient. Not recorded
  // means that no run filled it and the two fields above fully describe the tail, as
  // in the checkpoints built by the step-level tests.
  history_log ops;
  bool        ops_recorded = false;

  // The corrector iterations the accepted attempt took: the k_iter iterates f
  // was evaluated at (slot-major, the prediction first), the scale of each
  // solve, and the index of the iteration matrix in the store.
  std::vector<T> iter;
  int            k_iter = 0;
  double         s_iter = 1.0;
  std::size_t    mat    = 0;

  std::size_t n() const { return n_states; }

  // Nordsieck slot 0, which is the state the step starts from; empty where the
  // store kept no history for this step.
  const T* start_state() const { return zn.data(); }

  // `slots` of the history kept, all of them where negative.
  void capture(const stepper_type& st, const std::vector<Value>& x_in,
               double t_in, double dt_in, int slots = -1)
  {
    st.save_carry(carry);
    n_states = x_in.size();
    const int keep = slots < 0 ? carry.q + 1 : std::min(slots, carry.q + 1);
    zn.assign(static_cast<std::size_t>(keep) * n_states, T());
    for (int j = 0; j < keep; ++j) {
      const auto& slot = st.zn(j);
      for (std::size_t i = 0; i < n_states; ++i)
        zn[static_cast<std::size_t>(j) * n_states + i] =
            ad_traits::store_as<T>(slot[i]);
    }
    t  = t_in;
    dt = dt_in;
  }


  // The tail on a stepper of any value type, for the reverse replay and for a
  // forward reference over the recorded sequence. Every operation in it is a
  // decision of the forward run, replayed rather than taken again.
  template<class St, class RSys>
  void apply_tail(St& st, RSys& sys) const
  {
    st.complete_step();
    // The Nordsieck interpolant is anchored at tn_current, which the controller
    // sets here and the replay must set as well.
    st.set_tn_current(t + dt);
    st.prepare_dense_output();
    if (ops_recorded) {
      for (const history_entry& e : ops) {
        switch (e.op) {
          case history_op::rescale:
            st.rescale(static_cast<typename St::time_type>(e.value)); break;
          case history_op::order:
            st.set_order_for_next_step(static_cast<int>(e.value)); break;
          // An order increase reads the top slot, which the controller first fills
          // with the accumulated correction.
          case history_op::save_acor:  st.save_acor_to_zn_qmax(); break;
          case history_op::hscale:     st.set_hscale(e.value); break;
          case history_op::reload_zn1: st.reload_zn1_from_f(sys.first); break;
          case history_op::complete:   break;   // the cut, applied above
        }
      }
    } else {
      if (q_next > carry.q) st.save_acor_to_zn_qmax();
      if (q_next != carry.q) st.set_order_for_next_step(q_next);
      if (std::abs(eta - 1.0) > 1e-14)
        st.rescale(static_cast<typename St::time_type>(eta));
    }
  }

};

// ============================================================================
//  equation_solver
//
//  The iteration matrix of a multistep corrector, (1/gamma_p) I - J(x, t), as
//  factorized in the forward run: rebuilt from the recorded point, time and
//  gamma_p, on values alone, and factorized once for all steps that iterated
//  against it. The sweep solves with the transpose. A second matrix, built at a
//  point and gamma given by the caller, serves a corrector adjoint that does not
//  converge with the frozen one.
// ============================================================================

template<class JacFunc, class T = double, bool Sparse = false>
class equation_solver {
public:
  explicit equation_solver(JacFunc& jac) : m_jac(&jac) {
    m_lu.set_frozen(true);
    m_fresh.set_frozen(true);
  }

  // The matrix under `key`; a no-op when that key is the current one.
  void prepare_frozen(const std::vector<double>& x, double t, double inv_gamma_p,
                      std::size_t key) {
    if (m_held && key == m_key) return;
    const std::size_t n = x.size();
    m_x.assign(x.begin(), x.end());
    m_lu.resize(m_x);
    { auto _tp = m_prof.timer(cppde::prof_cat::jac_eval);
      m_lu.call_jacobian(*m_jac, m_x, T(t)); }
    { auto _tp = m_prof.timer(cppde::prof_cat::w_build);
      m_lu.build_W(n, T(inv_gamma_p)); }
    { auto _tp = m_prof.timer(cppde::prof_cat::lu_factor);
      m_lu.factorize_built_W(); }
    m_held = true;
    m_key = key;
  }

  // The second matrix under `key`, beside the frozen one, which is not modified.
  void prepare_fresh(const std::vector<double>& x, double t, double inv_gamma,
                     std::size_t key) {
    if (m_fresh_held && key == m_fresh_key) return;
    const std::size_t n = x.size();
    m_fx.assign(x.begin(), x.end());
    m_fresh.resize(m_fx);
    { auto _tp = m_prof.timer(cppde::prof_cat::jac_eval);
      m_fresh.call_jacobian(*m_jac, m_fx, T(t)); }
    { auto _tp = m_prof.timer(cppde::prof_cat::w_build);
      m_fresh.build_W(n, T(inv_gamma)); }
    { auto _tp = m_prof.timer(cppde::prof_cat::lu_factor);
      m_fresh.factorize_built_W(); }
    m_fresh_held = true;
    m_fresh_key = key;
  }

  // Drops both matrices, so the next prepare builds them anew.
  void forget() { m_held = false; m_fresh_held = false; }

  void transposed(std::vector<T>& b) {
    auto _tp = m_prof.timer(cppde::prof_cat::rev_solve);
    m_lu.solve_transposed(b);
  }

  void fresh_transposed(std::vector<T>& b) {
    auto _tp = m_prof.timer(cppde::prof_cat::rev_solve);
    m_fresh.solve_transposed(b);
  }

  // Per-category timings to stderr. Compiled out without CPPDE_PROFILE.
  void report_profile() const { m_prof.report("cppDE reverse linear algebra"); }

private:
  JacFunc*               m_jac;
  cppde::lu_W<T, Sparse> m_lu, m_fresh;
  std::vector<T>         m_x, m_fx;
  bool                   m_held = false, m_fresh_held = false;
  std::size_t            m_key = 0, m_fresh_key = 0;
  cppde::profiler        m_prof;
};

}  // namespace reverse
}  // namespace cppde

#endif  // CPPDE_REVERSE_STEP_HPP
