/*
 Multistepper Controller: step-size and order control
 =====================================================

 Wraps cppde::multistepper (Nordsieck-based) and provides the step
 acceptance/rejection pipeline with internal retry loop:

 1. Apply pending order/step-size changes
 2. Internal retry loop:
    a. Predict Nordsieck array (ndfPredict)
    b. Set NDF/BDF/Adams coefficients
    c. Newton corrector solve with Jacobian retry on stale J
    d. Error test with:
       - nef counter: after MXNEF1 failures, force order reduction
       - q==1 restart: reload zn[1] = h*f(tn, zn[0])
       - LONG_WAIT for qwait after restart
 3. On success: complete step, prepare next step, set eta

 Applies to every multistepper instantiation: BDF (with optional NDF kappa) and
 Adams, for double and AD types.

 References:
 - Shampine & Reichelt, "The MATLAB ODE Suite",
   SIAM J. Sci. Comput. 18(1), 1997 (NDF kappa modification)
 - Hairer & Wanner, "Solving ODEs II", Ch. III

 Copyright (C) 2026 Simon Beyer

 Portions of this file (step acceptance/rejection logic, eta/qwait
 control, BIAS safety factors, order-change and J-staleness pipeline)
 are derived from SUNDIALS/CVODE(S) (cvode.c), Copyright (c) 2002-2024
 Lawrence Livermore National Security and Southern Methodist
 University, distributed under the BSD-3-Clause license.  See
 inst/COPYRIGHTS for the full license text.
 */

#ifndef CPPDE_MULTISTEPPER_CONTROLLER_HPP
#define CPPDE_MULTISTEPPER_CONTROLLER_HPP

#include <cmath>
#include <algorithm>
#include <cassert>
#include <type_traits>
#include <utility>
#include <cppde/cppde_multistepper.hpp>
#include <cppde/cppde_utils.hpp>
#include <cppde/cppde_dual_slab.hpp>

namespace cppde {

// (scalar_value is in cppde::ndf_detail, defined in cppde_multistepper.hpp)

// ============================================================================
//  multistepper_controller<Stepper>
//
//  Step-size and order controller for any cppde::multistepper instantiation,
//  for double and AD types; the error norms are computed by the stepper and are
//  AD-aware.
// ============================================================================

template<class Stepper>
class multistepper_controller
{
public:

  typedef Stepper                              stepper_type;
  typedef typename stepper_type::value_type    value_type;
  typedef typename stepper_type::state_type    state_type;
  typedef typename stepper_type::deriv_type    deriv_type;
  typedef value_type                           time_type;   // external: matches value_type for API compat
  typedef typename stepper_type::resizer_type  resizer_type;

  typedef state_wrapper<state_type>            wrapped_state_type;

  // ====================================================================
  //  Constructor
  // ====================================================================

  multistepper_controller(
    double atol = 1.0e-6,
    double rtol = 1.0e-6)
    : m_atol(atol)
    , m_rtol(rtol)
    , m_n_accepted(0)
    , m_n_rejected(0)
  {}

  // The slab-bound tangent pointers refer to the storage of this object, so a
  // copy would leave two objects with the same addresses. Moving is safe, a
  // vector move preserves data().
  multistepper_controller(const multistepper_controller&)            = delete;
  multistepper_controller& operator=(const multistepper_controller&) = delete;
  multistepper_controller(multistepper_controller&&)                 = default;
  multistepper_controller& operator=(multistepper_controller&&)      = default;

  // Stores n_sens and primes the slabs of the inner stepper and of
  // m_xerr/m_xnew/m_ftemp. These may still have size 0 here; the resize_*
  // helpers prime again after a resize. No-op for a value_type that is not a
  // dynamic dual.
  void prepare_sensitivities(unsigned n_sens)
  {
    m_n_sens = n_sens;
    m_stepper.prepare_sensitivities(n_sens);
    if constexpr (detail::is_dynamic_dual<value_type>::value) {
      if (n_sens == 0) return;
      if (!m_xerr.m_v.empty())
        m_xerr_slab.prime(m_xerr.m_v,
                          static_cast<unsigned>(m_xerr.m_v.size()), n_sens);
      if (!m_xnew.m_v.empty())
        m_xnew_slab.prime(m_xnew.m_v,
                          static_cast<unsigned>(m_xnew.m_v.size()), n_sens);
      if (!m_ftemp.m_v.empty())
        m_ftemp_slab.prime(m_ftemp.m_v,
                           static_cast<unsigned>(m_ftemp.m_v.size()), n_sens);
    }
  }

  // ====================================================================
  //  try_step: in-place
  // ====================================================================

  template<class System>
  controlled_step_result try_step(
      System& system,
      state_type& x,
      time_type& t,
      time_type& dt)
  {
    m_xnew_resizer.adjust_size(x, [this](const auto& s) {
      return this->resize_xnew(s);
    });

    controlled_step_result result = try_step(system, x, t, m_xnew.m_v, dt);

    if (result == success) {
      std::swap(x, m_xnew.m_v);
    }
    return result;
  }
  // ====================================================================
  //  try_step: the step acceptance and rejection pipeline
  //
  //  Retries internally, as cvStep does: a Newton convergence failure with a
  //  fresh Jacobian, an error-test failure with a reduced step, then an order
  //  reduction and finally a restart at order one. It returns fail only when
  //  the retry budget is exhausted.
  // ====================================================================

  template<class System>
  controlled_step_result try_step(
      System& system,
      const state_type& x,
      time_type& t,
      state_type& x_out,
      time_type& dt)
  {
    using std::pow;
    using std::abs;

    // --- Resize ---
    m_xerr_resizer.adjust_size(x, [this](const auto& s) {
      return this->resize_xerr(s);
    });

    // --- Initialize stepper on first call ---
    if (!m_stepper.is_initialized()) {
      auto& sys = system;
      auto& deriv_func = sys.first;

      m_ftemp_resizer.adjust_size(x, [this](const auto& s) {
        return this->resize_ftemp(s);
      });
      deriv_func(x, m_ftemp.m_v, value_type(t));

      m_stepper.set_tolerances(m_atol, m_rtol);
      m_stepper.initialize(x, t, m_ftemp.m_v, dt);
    }

    // ================================================================
    //  internal retry loop
    // ================================================================

    m_stalled = false;
    int ncf = 0;   // Newton convergence failure count (this step attempt)
    int nef = 0;   // Error test failure count (this step attempt)

    // nflag: whether a Jacobian setup is forced
    // FIRST_CALL: normal setup decision (convfail = CV_NO_FAILURES)
    // PREV_ERR_FAIL: forced setup (convfail = CV_NO_FAILURES)
    // PREV_CONV_FAIL: forced setup (convfail = CV_FAIL_OTHER)
    enum class NFlag { first_call, prev_err_fail, prev_conv_fail };
    NFlag nflag = NFlag::first_call;

    // Stepper's convfail type
    using convfail_t = typename std::decay_t<decltype(m_stepper)>::convfail_t;

    for (;;) {

  // --- HMIN guard ------------------------------------------------
  // Aborts once t + h == t in double, where no step makes representable
  // progress: a roundoff-dominated error estimate could otherwise keep the
  // retry loop from terminating. The test uses tn_abs and not max(tn_abs, 1),
  // so a stiff AD-extended system can take a sub-eps step near t = 0 while the
  // floor grows with t.
      {
        using ndf_detail::scalar_value;
        const double tn_abs = std::abs(static_cast<double>(scalar_value(t)));
        const double dt_abs = std::abs(static_cast<double>(scalar_value(dt)));
        const double h_floor = std::numeric_limits<double>::epsilon() * tn_abs;
        if (dt_abs <= h_floor) {
          ++m_n_rejected;
          m_stalled = true;
          return fail;
        }
      }

  // --- callSetup and convfail decision (cvNlsNewton) ---
  //
  // callSetup is set after a convergence or error failure, on the first call,
  // at the MSBP interval, or when gamrat drifts past DGMAX. convfail is then
  // no_failures, and fail_other after a Newton failure, which forces a fresh
  // Jacobian.
      bool force_setup = (nflag == NFlag::prev_conv_fail)
      || (nflag == NFlag::prev_err_fail);

      convfail_t convfail = (nflag == NFlag::first_call || nflag == NFlag::prev_err_fail)
        ? convfail_t::no_failures
      : convfail_t::fail_other;

      // --- Call the NDF stepper: rescale + predict + set + Newton ---
      m_stepper.do_step(system, x, t, x_out, dt, m_xerr.m_v, force_setup, convfail);

      // ============================================================
      //  Newton convergence check
      // ============================================================
      if (!m_stepper.newton_converged()) {
        ++ncf;
        m_h_failed = static_cast<double>(ndf_detail::scalar_value(m_stepper.h()));
        m_stepper.set_etamax(1.0);   // prevent h increase after recovery

        // Max convergence failures: unrecoverable
        if (ncf >= ndf_constants::MXNCF) {
          ++m_n_rejected;
          return fail;
        }

        // Reduce step size and retry
        double eta_cf = std::max(
          static_cast<double>(ndf_constants::ETACF),
          static_cast<double>(ndf_constants::ETAMIN));
        m_stepper.invalidate_lu();
        m_stepper.rescale(eta_cf);
        dt = m_stepper.h();

        nflag = NFlag::prev_conv_fail;
        ++m_n_rejected;
        continue;   // retry: predict again
      }

      // ============================================================
      //  Error test
      // ============================================================
      double dsm = m_stepper.error_norm();

      if (dsm <= 1.0) {
        // === Step accepted: break out of retry loop ===

        time_type t_new = t + m_stepper.h();

        // Complete step: update Nordsieck array
        m_stepper.complete_step();
        m_stepper.stald_record();
        m_stepper.set_tn_current(t_new);

        // Snapshot of the Nordsieck array for dense output, before order and
        // step-size changes. Taken only for steps whose interval is
        // interpolated.
        if (dense_output_needed(t_new))
          m_stepper.prepare_dense_output();

        // --- Order/step-size selection ---
        prepare_next_step(dsm);

        // --- etamax for next step ---
        if (m_stepper.nst() <= ndf_constants::SMALL_NST) {
          m_stepper.set_etamax(ndf_constants::ETAMX2);
        } else {
          m_stepper.set_etamax(ndf_constants::ETAMX3);
        }

        // Advance time
        t = t_new;

        // Set dt for next step
        dt = m_stepper.h() * m_eta;

        // Rescale Nordsieck if eta != 1
        if (std::abs(m_eta - 1.0) > 1e-14) {
          m_stepper.rescale(m_eta);
        }

        ++m_n_accepted;
        return success;
      }

      // === Error test failed ===
      ++nef;
      m_h_failed = static_cast<double>(ndf_detail::scalar_value(m_stepper.h()));
      nflag = NFlag::prev_err_fail;
      m_stepper.restore();

      // Max error test failures: unrecoverable
      if (nef >= ndf_constants::MXNEF) {
        ++m_n_rejected;
        return fail;
      }

      // Set etamax = 1 to prevent step size increase after recovery
      m_stepper.set_etamax(1.0);

      if (nef <= ndf_constants::MXNEF1) {
        // --- Normal error test retry: reduce h and try again ---
        int L = m_stepper.current_order() + 1;
        double eta = 1.0 / (pow(ndf_constants::BIAS2 * dsm, 1.0 / L)
                              + ndf_constants::ADDON);
        eta = std::max(ndf_constants::ETAMIN, eta);

        // After SMALL_NEF failures, additionally clamp eta
        if (nef >= ndf_constants::SMALL_NEF) {
          eta = std::min(eta, ndf_constants::ETAMXF);
        }

        m_stepper.rescale(eta);
        dt = m_stepper.h();
        ++m_n_rejected;
        continue;   // retry
      }

      // --- After MXNEF1 failures: force order reduction ---
      if (m_stepper.current_order() > 1) {
        double eta = ndf_constants::ETAMIN;
        m_stepper.set_order_for_next_step(m_stepper.current_order() - 1);
        m_stepper.set_qwait(m_stepper.current_order() + 1);  // L = new q + 1
        m_stepper.rescale(eta);
        dt = m_stepper.h();
        ++m_n_rejected;
        continue;   // retry
      }

  // --- At order 1: full restart with a fresh step estimate ---
  //
  // Instead of a reduction by ETAMIN, the step is derived from the curvature of
  // the solution, clamped below the step that just failed and above the floor.
      {
        using odeint_utils::scalar_value;

        double tn_abs = std::abs(static_cast<double>(scalar_value(t)));
        double h_min = 4.0 * std::numeric_limits<double>::epsilon()
                     * std::max(tn_abs, 1.0);
        double h_cur = std::abs(static_cast<double>(scalar_value(m_stepper.h())));

        auto& deriv_func = system.first;
        state_type& x_cur = const_cast<state_type&>(x);
        double h_est = odeint_utils::curvature_step<value_type>(
            deriv_func, x_cur, t, m_atol, m_rtol, m_stepper.sens_err_con());

        // Clamp: at most the h that just failed, at least the floor.
        h_est = std::min(h_est, h_cur);
        h_est = std::max(h_est, h_min);

        time_type h_new = time_type(h_est);
        m_stepper.set_hscale(h_new);
        m_stepper.set_qwait(ndf_constants::LONG_WAIT);
        m_stepper.reload_zn1_from_f(deriv_func);

        dt = h_new;
        ++m_n_rejected;
        continue;   // retry
      }

    } // end retry loop
  }

private:

  // ====================================================================
  //  prepare_next_step: order/step-size selection
  // ====================================================================

  void prepare_next_step(double dsm)
  {
    // If etamax == 1, defer step size or order changes.
    if (m_stepper.etamax() <= 1.0 + 1e-14) {
      m_stepper.set_qwait(std::max(m_stepper.qwait(), 2));
      m_eta = 1.0;
      stald_reduce();
      return;
    }

    // ----------------------------------------------------------------
    //  Step-size and order selection
    //
    //  Classical CVODE: etaq from compute_etaq (BIAS2), cvChooseEta on
    //  raw etaqm1/etaq/etaqp1.
    // ----------------------------------------------------------------

    const bool order_decision_step = (m_stepper.qwait() == 0);

    // etaq for the CURRENT order.
    double etaq = m_stepper.compute_etaq(dsm);

    int  new_q        = m_stepper.current_order();
    m_eta = etaq;

    if (order_decision_step) {
      // Order-down/up candidates.
      double etaqm1 = m_stepper.compute_etaqm1();
      double etaqp1 = m_stepper.compute_etaqp1();

      // cvChooseEta on the candidates
      double etam = std::max({etaqm1, etaq, etaqp1});

      if (etam < ndf_constants::THRESH) {
        m_eta = 1.0;
        new_q = m_stepper.current_order();
      } else if (etam == etaq) {
        m_eta = etaq;
        new_q = m_stepper.current_order();
      } else if (etam == etaqm1) {
        m_eta = etaqm1;
        new_q = m_stepper.current_order() - 1;
      } else {
        m_eta = etaqp1;
        new_q = m_stepper.current_order() + 1;
      }
    }

    // A STALD order reduction overrides any choice except a decrease, as in
    // cvBDFStab.
    if (new_q >= m_stepper.current_order() && stald_reduce()) return;

    if (order_decision_step) {
      if (new_q > m_stepper.current_order())
        m_stepper.save_acor_to_zn_qmax();

      if (new_q != m_stepper.current_order()) {
        m_stepper.set_order_for_next_step(new_q);
        // Order changed: wait L steps before next order decision
        // (matches CVODE cvAdjustParams: qwait = L after order change)
        m_stepper.set_qwait(m_stepper.current_L());
      } else {
        // Order unchanged: CVODE uses qwait = 2 here (cvPrepareNextStep),
        // allowing more frequent order re-evaluation and faster adaptation.
        m_stepper.set_qwait(2);
      }
    }

    apply_eta_limits();
  }

  // Reduces the order by one, at the step size of order q-1, when STALD finds
  // the dominant root outside the stability region of the current order.
  bool stald_reduce()
  {
    if (!m_stepper.stald_violation()) return false;
    m_eta = std::min(m_stepper.compute_etaqm1(), m_stepper.etamax());
    m_stepper.set_order_for_next_step(m_stepper.current_order() - 1);
    m_stepper.set_qwait(m_stepper.current_L());
    return true;
  }

  bool dense_output_needed(time_type t_new) const
  {
    if (m_dense_always) return true;
    return m_dense_forward ? (t_new >= m_dense_next) : (t_new <= m_dense_next);
  }

  // ====================================================================
  //  apply_eta_limits: clamp eta to the allowed range
  // ====================================================================

  void apply_eta_limits()
  {
    if (m_eta < ndf_constants::THRESH) {
      m_eta = 1.0;
    } else {
      m_eta = std::min(m_eta, m_stepper.etamax());
      // No hmax is defined, hence no upper limit.
    }
  }

public:
  // ====================================================================
  //  Dense-output demand
  //
  //  The driver announces the next interpolation time, and steps that end
  //  before it are not snapshotted. `always` disables this selection and is the
  //  default: root finding and a termination predicate interpolate at arbitrary
  //  times.
  // ====================================================================

  void set_dense_demand(time_type next_eval, bool always, bool forward)
  {
    m_dense_next    = next_eval;
    m_dense_always  = always;
    m_dense_forward = forward;
  }

  // ====================================================================
  //  Event handling
  // ====================================================================

  void reset_after_event(time_type /*dt_before*/)
  {
    m_stepper.invalidate_lu();
  }

  void restart_from_order1(const state_type& x, time_type t, time_type dt)
  {
    m_stepper.restart_from_order1(x, t, dt);
  }
  // ====================================================================
  //  Accessors
  // ====================================================================

  stepper_type&       stepper()       { return m_stepper; }
  const stepper_type& stepper() const { return m_stepper; }

  double atol() const { return m_atol; }
  bool sens_err_con() const { return m_stepper.sens_err_con(); }
  double rtol() const { return m_rtol; }
  void set_tolerances(double atol, double rtol)
  {
    m_atol = atol; m_rtol = rtol;
    m_stepper.set_tolerances(atol, rtol);
  }

  int  current_method_order() const { return m_stepper.current_order(); }

  // --- Diagnostics ---
  int n_accepted() const { return m_n_accepted; }
  int n_rejected() const { return m_n_rejected; }
  int n_fevals()   const { return m_stepper.n_fevals(); }
  int n_jevals()   const { return m_stepper.n_jevals(); }
  int n_setups()   const { return m_stepper.n_setups(); }

  // Whether the last try_step failed at the step floor, and the signed size of
  // the last attempt that failed the error test or the corrector.
  bool   stalled()     const { return m_stalled; }
  double failed_step() const { return m_h_failed; }

  // --- Profiler ---
  mutable cppde::profiler m_prof;
  void finalize_profiler() const { m_prof.merge(m_stepper.m_prof); }

  // Compile-time label derived from the multistep_method of the stepper, which
  // identifies the instantiation in the profile output.
  static constexpr const char* method_label() {
    using M = cppde::multistep_method;
    switch (stepper_type::method) {
      case M::bdf:    return "cppDE BDF";
      case M::adams:  return "cppDE Adams";
    }
    return "cppDE multistep";
  }

  void report_profiler(const char* label = nullptr) const {
    finalize_profiler();
    m_prof.report(label ? label : method_label());
#ifdef CPPDE_PROFILE
    m_stepper.report_setup_triggers();
#endif
  }

  template<class StateType>
  void adjust_size(const StateType& x)
  {
    resize_xerr(x);
    resize_xnew(x);
    m_stepper.adjust_size(x);
  }
private:

  // ====================================================================
  //  Resize helpers
  // ====================================================================

  template<class StateIn>
  bool resize_xerr(const StateIn& x)
  {
    bool resized = adjust_size_by_resizeability(m_xerr, x);
    if (resized && m_n_sens != 0)
      m_xerr_slab.prime(m_xerr.m_v,
                        static_cast<unsigned>(m_xerr.m_v.size()), m_n_sens);
    return resized;
  }

  template<class StateIn>
  bool resize_xnew(const StateIn& x)
  {
    bool resized = adjust_size_by_resizeability(m_xnew, x);
    if (resized && m_n_sens != 0)
      m_xnew_slab.prime(m_xnew.m_v,
                        static_cast<unsigned>(m_xnew.m_v.size()), m_n_sens);
    return resized;
  }

  template<class StateIn>
  bool resize_ftemp(const StateIn& x)
  {
    bool resized = adjust_size_by_resizeability(m_ftemp, x);
    if (resized && m_n_sens != 0)
      m_ftemp_slab.prime(m_ftemp.m_v,
                         static_cast<unsigned>(m_ftemp.m_v.size()), m_n_sens);
    return resized;
  }
  // ====================================================================
  //  Members
  // ====================================================================

  stepper_type       m_stepper;
  resizer_type       m_xerr_resizer;
  resizer_type       m_xnew_resizer;
  resizer_type       m_ftemp_resizer;
  wrapped_state_type m_xerr;
  wrapped_state_type m_xnew;
  wrapped_state_type m_ftemp;   // for initial f evaluation

  // SoA tangent slabs for the dynamic-dual heap path (empty stubs otherwise).
  detail::tangent_slab<value_type> m_xerr_slab;
  detail::tangent_slab<value_type> m_xnew_slab;
  detail::tangent_slab<value_type> m_ftemp_slab;
  unsigned m_n_sens = 0;

  double m_atol, m_rtol;

  double m_eta = 1.0;   // step-size ratio (stored for cvPrepareNextStep)

  // --- Dense-output demand (see set_dense_demand) ---
  time_type m_dense_next    = time_type(0);
  bool      m_dense_always  = true;
  bool      m_dense_forward = true;

  int m_n_accepted;
  int m_n_rejected;

  bool   m_stalled  = false;
  double m_h_failed = 0.0;
};

} // namespace cppde

#endif // CPPDE_MULTISTEPPER_CONTROLLER_HPP
