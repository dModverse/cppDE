/*
 The reverse trajectory: checkpoint store, reverse loop, seeds at the
 observation times.

 The forward run stores one checkpoint per accepted step, the step of every
 observation, and every intervention; this header holds them. The backward
 sweep is defined in cppde_adjoint_step.hpp and returns the cotangent of the
 trajectory start and, summed over every step, that of the parameters.

 Observations are at interpolated times and enter through the continuous
 extension of a step; one before the first step reaches the initial state directly.

 The step grid is not differentiated: a step reads the state from the previous
 one, and the step size is a constant read from the checkpoint. See "Internal
 numerical differentiation" in
 https://dmodverse.github.io/cppDE/articles/methods-reverse-checks.html.

 Copyright (C) 2026 Simon Beyer
 */

#ifndef CPPDE_REVERSE_TRAJECTORY_HPP
#define CPPDE_REVERSE_TRAJECTORY_HPP

#include <cstddef>
#include <cstdint>
#include <vector>

#include <cppde/cppde_event_engine.hpp>
#include <cppde/cppde_onestep_controller.hpp>
#include <cppde/cppde_profiler.hpp>
#include <cppde/cppde_adjoint_step.hpp>
#include <cppde/cppde_reverse_step.hpp>
#include <cppde/cppde_saltation.hpp>

namespace cppde {
namespace reverse {

// ============================================================================
//  event_record<T>
//
//  One intervention between two steps, as required by the reverse mode: the
//  events that fired, the state on both sides of the jump, and the step size the
//  stepper was restarted with.
//
//  The set of fired events and the root time are control decisions and are read
//  back, not decided again. The arithmetic is replayed: the saltation sandwich for
//  a root event, the reset for a fixed one, and the restart, which for a multistep
//  method rebuilds the whole Nordsieck history from the post-jump state, so that
//  the Nordsieck carry then depends on that state only.
// ============================================================================

template<class T>
struct event_record {
  static constexpr std::size_t npos = static_cast<std::size_t>(-1);

  std::size_t after_step = 0;    // accepted steps before it
  double      t          = 0.0;  // time of the jump
  double      t_before   = 0.0;  // time of the state entering it
  bool        root       = false;
  bool        restart    = false;
  bool        crossing   = false;  // restart after a stall, no event fired
  double      dt_restart = 0.0;

  std::vector<T> x_before, x_after;
  std::vector<cppde::detail::TriggeredEvent> triggered;
  // Root conditions a fixed jump switched on, in the order the engine applied
  // them on the event surface. Empty unless a model has both kinds.
  std::vector<std::size_t> switched;
  // The modes of the state switches on both sides; empty where none changed.
  std::vector<signed char> modes_before, modes_after;
};

// ============================================================================
//  trajectory_store<Stepper, T>
//
//  The record of the forward run. Filled through two calls, both cheap enough
//  for the integration loop:
//
//    capture(stepper, x, t, dt)   after an accepted step, with the step start
//    observe(t, x)                at every observer call, with the observed value
//
//  observe() records the number of steps taken before it, which assigns an
//  observation to the step whose bracket contains it. Zero means the initial
//  state, before any step ran.
// ============================================================================

// The part of a multistep history a checkpoint keeps: every slot, which the
// traces of adjoint_grid read; slot 0, the start state, which the flow of refine
// reads; or slot 0 of the first step alone, for all other sweeps. A one-step
// checkpoint always keeps the state.
enum class history_slots { all, start, first };

template<class Stepper, class T = double>
class trajectory_store {
public:
  using checkpoint_type = step_checkpoint<Stepper, T>;

  void keep_history(history_slots h) { m_history = h; }
  // The number of history slots kept in the checkpoint of the next step, negative for all.
  int next_slots() const {
    if (m_history == history_slots::all) return -1;
    return (m_history == history_slots::start || m_steps.empty()) ? 1 : 0;
  }

  // A multistep iteration matrix (1/gamma_p) I - J(x, t), values only, and the
  // step whose switch modes J was evaluated under.
  struct iteration_matrix {
    std::vector<double> x;
    double t = 0.0;
    double inv_gamma_p = 0.0;
    std::size_t modes_step = 0;
  };

  struct observation {
    double      t;
    std::size_t step;   // accepted steps before it; 0 is the trajectory start
    // The event whose post-jump state this is, rather than an interpolation
    // inside the step above. npos for every ordinary observation.
    std::size_t event = event_record<T>::npos;
  };

  void clear() {
    m_steps.clear(); m_obs.clear(); m_obs_x.clear(); m_events.clear(); m_mats.clear();
    m_n = 0;
    m_modes.clear(); m_n_modes = 0;
  }

  void reserve(std::size_t n_steps, std::size_t n_obs) {
    m_steps.reserve(n_steps);
    m_obs.reserve(n_obs);
  }

  template<class Value>
  void capture(const Stepper& st, const std::vector<Value>& x,
               double t, double dt)
  {
    auto _tp = m_prof.timer(cppde::prof_cat::rev_checkpoint);
    const int slots = next_slots();
    m_steps.emplace_back();
    m_steps.back().capture(st, x, t, dt, slots);
  }

  // The modes of the state switches during the step just accepted. No effect
  // for a model without switches.
  void note_modes() {
    const switch_modes& sw = switch_mode_sink();
    if (sw.n == 0) return;
    m_n_modes = sw.n;
    m_modes.insert(m_modes.end(), sw.m, sw.m + sw.n);
  }

  // Sets the modes of step k, which every evaluation of f in the sweep of step k
  // reads.
  void use_step_modes(std::size_t k) const {
    if (m_n_modes == 0 || (k + 1) * m_n_modes > m_modes.size()) return;
    const switch_modes& sw = switch_mode_sink();
    for (std::size_t i = 0; i < m_n_modes && i < sw.n; ++i)
      sw.m[i] = m_modes[k * m_n_modes + i];
  }

  // A checkpoint filled by the collector, for a family whose step-to-step state
  // cannot be read from the stepper after the step.
  void push(const checkpoint_type& cp) { m_steps.push_back(cp); }

  // The post-jump state is observed at the time of the jump, before or after the
  // event note depending on the site that fired it, so the marking runs in both
  // directions: push_event scans backwards over the observations at that time,
  // observe() forwards while the window is open. A root event also observes just
  // before the jump, at a time just below t, so the backward scan stops at the
  // first time that differs. It also stops at an observation made before the step
  // in which the jump was located.
  void observe(double t) {
    std::size_t ev = event_record<T>::npos;
    if (m_open_event != event_record<T>::npos) {
      if (t == m_open_t) ev = m_open_event;
      else               m_open_event = event_record<T>::npos;
    }
    m_obs.push_back(observation{t, m_steps.size(), ev});
  }

  // The same, with the observed value, the reference for the value correction of a
  // refined sweep. It also records the state count, because a run over a single
  // time has no checkpoint.
  template<class X>
  void observe(double t, const X& x) {
    m_n = x.size();
    observe(t);
    for (std::size_t i = 0; i < m_n; ++i)
      m_obs_x.push_back(static_cast<double>(ad_traits::scalar_value(x[i])));
  }

  // The value observation i recorded, nullptr where observe() had none.
  const double* obs_state(std::size_t i) const {
    return (m_n > 0 && (i + 1) * m_n <= m_obs_x.size()) ? m_obs_x.data() + i * m_n
                                                         : nullptr;
  }

  void push_event(const event_record<T>& e) {
    m_events.push_back(e);
    const std::size_t idx = m_events.size() - 1;
    for (std::size_t i = m_obs.size(); i-- > 0;) {
      if (m_obs[i].t != e.t || m_obs[i].step < e.after_step) break;
      m_obs[i].event = idx;
    }
    m_open_event = idx;
    m_open_t     = e.t;
  }

  void push_matrix(iteration_matrix m) { m_mats.push_back(std::move(m)); }
  std::size_t n_matrices() const { return m_mats.size(); }
  const iteration_matrix& matrix(std::size_t i) const { return m_mats[i]; }

  std::size_t n_events() const { return m_events.size(); }
  const event_record<T>& event(std::size_t i) const { return m_events[i]; }

  // The intervention preceding a step, npos where the step continues the previous
  // one directly. A linear search over a list that is empty for most models.
  std::size_t event_before(std::size_t step) const {
    for (std::size_t i = 0; i < m_events.size(); ++i)
      if (m_events[i].after_step == step) return i;
    return event_record<T>::npos;
  }

  std::size_t n_steps() const { return m_steps.size(); }
  std::size_t n_obs()   const { return m_obs.size(); }
  std::size_t n_states() const {
    if (!m_steps.empty()) return m_steps.front().n();
    if (m_n > 0) return m_n;
    return m_events.empty() ? 0u : m_events.front().x_after.size();
  }

  const checkpoint_type& step(std::size_t k)    const { return m_steps[k]; }
  // The collector fills the tail record of a checkpoint only once the following step
  // has been accepted, when the operations in between are complete.
  checkpoint_type&       step_mut(std::size_t k)       { return m_steps[k]; }
  const observation&     obs(std::size_t i)     const { return m_obs[i]; }

private:
  std::vector<checkpoint_type> m_steps;
  std::vector<observation>     m_obs;
  std::vector<double>          m_obs_x;           // n values per observation
  std::vector<event_record<T>> m_events;
  std::vector<iteration_matrix> m_mats;
  std::size_t                  m_open_event = event_record<T>::npos;
  double                       m_open_t     = 0.0;
  std::size_t                  m_n          = 0;   // from observe(t, x)
  std::vector<signed char>     m_modes;           // per step, see note_modes()
  std::size_t                  m_n_modes    = 0;
  history_slots                m_history    = history_slots::all;
  cppde::profiler              m_prof;
};

// ============================================================================
//  step_collector
//
//  The step observer called by the dense driver, and the only code that reads a
//  live stepper. The state of the controller is not recorded: the grid it produced
//  is a constant in the reverse pass, so only the step and the final state of the
//  step are needed.
// ============================================================================

template<class DenseStepper, class Stepper, class T = double>
class step_collector {
public:
  step_collector(trajectory_store<Stepper, T>& store, DenseStepper& st, double dt0)
    : m_store(store), m_st(st)
  {
    (void)dt0;   // kept for call-site compatibility; the grid needs no seed
    if constexpr (snapshot_family) {
      st.controlled_stepper().stepper().set_step_snapshot(
          [this](double t, double h) { this->snapshot(t, h); });
      st.controlled_stepper().stepper().set_history_log(&m_hlog);
    }
  }

  // The engine's event observer, passed to integrate_times_dense beside the
  // step observer; both write into the same store.
  std::function<void(const cppde::detail::event_note<
                       typename DenseStepper::state_type>&)>
  event_observer() {
    return [this](const auto& e) { this->on_event(e); };
  }

  void operator()() {
    auto& ctl = m_st.controlled_stepper();

    if constexpr (snapshot_family) {
      // The Nordsieck carry is taken from the last snapshot before this acceptance; the
      // final state of the step and the controller's decisions are read here.
      m_pending.y.assign(m_st.current_state().begin(), m_st.current_state().end());
      m_pending.q_next = ctl.stepper().current_order();
      m_pending.eta    = static_cast<double>(ctl.stepper().hscale()) / m_pending.dt;
      record_corrector(ctl.stepper());
      hand_over_history();
      m_store.push(m_pending);
      m_store.note_modes();
      return;
    } else {
      // dt_old() and not current_time() - previous_time(): the controller advances t
      // by dt, and fl(t + dt) - t is not dt. The replay must use the step size of the
      // forward run, not a rounded version of it. The grid is not differentiated, so
      // the times in a checkpoint are values whatever the scalar type of the run.
      m_store.capture(ctl.stepper(), m_st.previous_state(),
                      ad_traits::scalar_value(m_st.previous_time()),
                      ad_traits::scalar_value(ctl.dt_old()));
      m_store.note_modes();
    }
  }

private:
  static constexpr bool snapshot_family = has_step_snapshot<Stepper>::value;

  // The history operations logged since the previous acceptance are, in order, the
  // tail of the previous step, the rejected attempts of this step, and the
  // completion and tail of this step. complete_step writes the cut: the operations
  // before it are replayed by the previous checkpoint, those after it open the
  // next window.
  void hand_over_history() {
    if constexpr (snapshot_family) {
      std::size_t cut = m_hlog.size();
      for (std::size_t i = m_hlog.size(); i-- > 0;)
        if (m_hlog[i].op == history_op::complete) { cut = i; break; }
      if (m_store.n_steps() > 0) {
        auto& prev = m_store.step_mut(m_store.n_steps() - 1);
        prev.ops.assign(m_hlog.begin(), m_hlog.begin() + cut);
        prev.ops_recorded = true;
      }
      m_hlog.erase(m_hlog.begin(),
                   m_hlog.begin() + (cut < m_hlog.size() ? cut + 1 : cut));
    }
  }

public:
  // Converts one intervention into a record. The store marks the observation the
  // jump produced, so an observer needs the store only.
  template<class Note>
  void on_event(const Note& e) {
    event_record<T> r;
    r.after_step = m_store.n_steps();
    r.t          = e.t;
    r.t_before   = e.t_before;
    r.root       = e.root;
    r.restart    = e.restart;
    r.crossing   = e.crossing;
    r.dt_restart = e.dt_restart;
    if (e.x_before) copy_state(*e.x_before, r.x_before);
    if (e.x_after)  copy_state(*e.x_after,  r.x_after);
    if (e.triggered) r.triggered = *e.triggered;
    if (e.switched)  r.switched  = *e.switched;
    if (e.modes_before) r.modes_before = *e.modes_before;
    if (e.modes_after)  r.modes_after  = *e.modes_after;
    m_store.push_event(r);
  }

  template<class State>
  static void copy_state(const State& in, std::vector<T>& out) {
    out.resize(in.size());
    for (std::size_t i = 0; i < in.size(); ++i)
      out[i] = ad_traits::store_as<T>(in[i]);
  }

private:
  // The iterations of the accepted attempt and, where it is new, the matrix of
  // these iterations.
  template<class St>
  void record_corrector(const St& st) {
    const auto& il = st.iterates();
    const std::size_t n = m_pending.y.size();
    m_pending.k_iter = il.k;
    m_pending.s_iter = st.iter_scale();
    m_pending.iter.resize(static_cast<std::size_t>(il.k) * n);
    for (int m = 0; m < il.k; ++m)
      for (std::size_t i = 0; i < n; ++i)
        m_pending.iter[static_cast<std::size_t>(m) * n + i] =
            ad_traits::store_as<T>(il.y[static_cast<std::size_t>(m)][i]);
    if (m_store.n_matrices() == 0 || st.matrix_generation() != m_mat_gen) {
      typename trajectory_store<Stepper, T>::iteration_matrix M;
      M.x = st.jac_point();
      M.t = st.jac_time();
      M.inv_gamma_p = st.inv_gamma_p();
      M.modes_step = m_store.n_steps();
      m_store.push_matrix(std::move(M));
      m_mat_gen = st.matrix_generation();
    }
    m_pending.mat = m_store.n_matrices() - 1;
  }

  void snapshot(double t, double h) {
    if constexpr (snapshot_family) {
      auto& st = m_st.controlled_stepper().stepper();
      m_pending.capture(st, st.zn(0), t, h, m_store.next_slots());
    } else {
      (void)t; (void)h;
    }
  }

  trajectory_store<Stepper, T>& m_store;
  DenseStepper&                 m_st;
  typename trajectory_store<Stepper, T>::checkpoint_type m_pending;
  history_log                   m_hlog;
  std::uint32_t                 m_mat_gen = 0;
};

}  // namespace reverse
}  // namespace cppde

#endif  // CPPDE_REVERSE_TRAJECTORY_HPP
