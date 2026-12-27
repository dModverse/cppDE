/*
 The integration loops that handle events: one over a controlled stepper, one
 over dense output.

 The loop structure is derived from Boost.Odeint's integrate_times by Karsten
 Ahnert, Mario Mulansky, and Christoph Koke (2011-2015), distributed under the
 Boost Software License, Version 1.0.

 Modified work (root finding, event application, restarts, AD support):
 Copyright (C) 2026 Simon Beyer
 */

#ifndef CPPDE_EVENT_ENGINE_HPP
#define CPPDE_EVENT_ENGINE_HPP

#include <vector>
#include <functional>
#include <cmath>
#include <limits>
#include <algorithm>
#include <type_traits>
#include <memory>
#include <stdexcept>
#include <cppde/cppde_sliding.hpp>
#include <cppde/cppde_switch_surface.hpp>
#include <cppde/cppde_step_checker.hpp>
#include <cppde/cppde_stepper_traits.hpp>
#include <cppde/cppde_profiler.hpp>
#include <cppde/cppde_utils.hpp>
#include <cppde/cppde_blas_threads.hpp>
#include <cppde/cppde_ad_traits.hpp>
#include <cppde/cppde_stepper_diagnostics.hpp>
#include <cppde/cppde_events.hpp>
#include <cppde/cppde_saltation.hpp>
#include <cppde/cppde_step_limits.hpp>

namespace cppde {
namespace detail {

// ============================================================================
// Unified stepper reset
//
// In this order: a multistep method discards the history and restarts at order
// one, a dense-output stepper reinitializes both buffers, a controlled stepper
// resets the PI controller, anything else does nothing.
// ============================================================================

template<class S, class State, class Time, class = void>
struct has_reinitialize_at_event : std::false_type {};

template<class S, class State, class Time>
struct has_reinitialize_at_event<S, State, Time,
                                std::void_t<decltype(std::declval<S&>().reinitialize_at_event(
                                    std::declval<State&>(), std::declval<Time>(), std::declval<Time&>()))>
> : std::true_type {};

template<class S, class State, class Time, class = void>
struct has_restart_from_order1 : std::false_type {};

template<class S, class State, class Time>
struct has_restart_from_order1<S, State, Time,
                               std::void_t<decltype(std::declval<S&>().restart_from_order1(
                                   std::declval<State&>(), std::declval<Time>(), std::declval<Time&>()))>
> : std::true_type {};

template<class S, class Time, class = void>
struct has_reset_after_event : std::false_type {};

template<class S, class Time>
struct has_reset_after_event<S, Time,
                            std::void_t<decltype(std::declval<S&>().reset_after_event(
                                std::declval<Time>()))>
> : std::true_type {};

// Detects a dense stepper that can move past a jump of the right-hand side in t
// without a step, see multistepper_dense_output::bridge().
template<class S, class State, class Time, class = void>
struct has_bridge : std::false_type {};

template<class S, class State, class Time>
struct has_bridge<S, State, Time,
                  std::void_t<decltype(std::declval<S&>().bridge(
                      std::declval<const State&>(), std::declval<Time>()))>
> : std::true_type {};

// Detects a dense stepper whose next step can be shortened to end at a given
// time.
template<class S, class Time, class = void>
struct has_limit_step : std::false_type {};

template<class S, class Time>
struct has_limit_step<S, Time,
                      std::void_t<decltype(std::declval<S&>().limit_step(
                          std::declval<Time>()))>
> : std::true_type {};

template<class S, class State, class Time>
inline void reset_stepper_unified(S& st, State& x, Time t, Time& dt) {
 if constexpr (::cppde::needs_restart_after_event_v<S>) {
   if constexpr (has_restart_from_order1<S, State, Time>::value) {
     st.restart_from_order1(x, t, dt);
   } else if constexpr (has_reinitialize_at_event<S, State, Time>::value) {
     st.reinitialize_at_event(x, t, dt);
   }
 } else if constexpr (has_reset_after_event<S, Time>::value) {
   st.reset_after_event(dt);
 } else if constexpr (has_reinitialize_at_event<S, State, Time>::value) {
   st.reinitialize_at_event(x, t, dt);
 } else {
   (void)st; (void)x; (void)t; (void)dt;
 }
}

// ============================================================================
// no_dt_estimator: sentinel type: "use dt as-is (no re-estimation)"
// ============================================================================

struct no_dt_estimator {};

// ============================================================================
// Record of one intervention between two steps.
//
// Which events fire and when is a control decision, which the reverse mode
// takes from this note and does not recompute; the effect of the jump on the
// state is arithmetic and is replayed. t_before is the time of the state
// entering the jump, the localized root time for a root event and the output
// time for a fixed one.
// ============================================================================

template<class State>
struct event_note {
  double t          = 0.0;
  double t_before   = 0.0;
  bool   root       = false;   // root-triggered, treated by the saltation batch
  bool   restart    = false;   // the stepper was reinitialized on the far side
  // A restart after the stepper stalled, see advance(): past a jump of the
  // right-hand side in t, or in place. The state follows f(t_before, x_before)
  // from t_before to t; no event fired.
  bool   crossing   = false;
  double dt_restart = 0.0;
  const State* x_before = nullptr;
  const State* x_after  = nullptr;
  const std::vector<TriggeredEvent>* triggered = nullptr;
  // Root conditions switched on by a fixed jump, in the order of application on
  // the event surface. Non-null only for a model with both kinds.
  const std::vector<size_t>* switched = nullptr;
  // The modes of the state switches on both sides of the jump. Null for a model
  // without switches and for a crossing, which does not change them.
  const std::vector<signed char>* modes_before = nullptr;
  const std::vector<signed char>* modes_after  = nullptr;
};

// ============================================================================
// EventEngine
// ============================================================================

template<class Stepper, class System, class State, class Time,
        class DtEstimator = no_dt_estimator>
class EventEngine {
public:
 using state_type = State;
 using time_type  = Time;
 using value_type = typename State::value_type;

 using TerminationFunc = std::function<bool(const State&, const Time&)>;
 using StepObserver    = std::function<void()>;
 using EventObserver   = std::function<void(const event_note<State>&)>;

 EventEngine(Stepper& st, System& sys,
             const std::vector<FixedEvent<State, value_type>>& fixed,
             const std::vector<RootEvent<State, Time>>& root,
             DtEstimator dt_est = DtEstimator())
   : m_st(st), m_sys(sys), m_fixed(fixed), m_root(root),
     m_dt_estimator(std::move(dt_est)) {
   for (const auto& e : m_root) m_has_modes = m_has_modes || e.mode >= 0;
   m_off_surface.assign(m_root.size(), false);
 }

 void set_termination(TerminationFunc f) { m_termination = std::move(f); }

 // Called after every accepted step of the dense loop, where the reverse mode
 // stores a checkpoint. The controlled loop has no such hook, so the reverse
 // mode requires dense output.
 void set_step_observer(StepObserver f) { m_step_obs = std::move(f); }

 // Called at every jump the dense loop applies, with the state on both sides.
 // The state is copied only if an observer is set.
 void set_event_observer(EventObserver f) { m_event_obs = std::move(f); }

 cppde::profiler& get_profiler() const {
   if constexpr (has_controlled_stepper_method<Stepper>::value) {
     return m_st.controlled_stepper().m_prof;
   } else {
     return m_st.m_prof;
   }
 }

private:
 void check_root_triggers(
     std::vector<TriggeredEvent>& triggered,
     const std::vector<double>& last_val,
     const std::vector<double>& curr_val,
     const std::vector<size_t>& fired,
     size_t max_trigger,
     const std::vector<State>& last_state, const std::vector<Time>& last_time)
 {
   triggered.clear();
   for (size_t i = 0; i < m_root.size(); ++i) {
     if (m_root[i].mode >= 0 && is_sliding(m_root[i].mode)) continue;
     if (m_root[i].mode >= 0 && last_val[i] == 0.0) {
       leave_surface(i, curr_val[i], last_state[i], last_time[i], triggered);
       continue;
     }
     if ((fired[i] < max_trigger || m_root[i].mode >= 0 || m_root[i].slide_exit >= 0) &&
         !std::isnan(last_val[i]) &&
         root_crossed(last_val[i], curr_val[i])) {
       triggered.push_back({i, last_val[i], curr_val[i]});
       if (m_root[i].mode >= 0) m_off_surface[i] = false;
     }
   }
 }

 // A switch leaving the surface shows no sign change; it counts as left once
 // |g| exceeds the residual and the rounding error of the root. Two such flips
 // in a row mean that the solution slides along the surface.
 void leave_surface(size_t i, double g, const State& x_lo, const Time& t_lo,
                    std::vector<TriggeredEvent>& triggered) {
   const auto& e = m_root[i];
   const bool on = switch_mode(e.mode);
   if (g == 0.0 || mode_holds(g, e.closed) == on) return;
   if (!(std::abs(g) > 4.0 * surface_noise(e, x_lo, t_lo))) return;
   if (m_off_surface[i])
     throw std::runtime_error(
         "a state switch chatters: the solution slides along the switching "
         "surface, which is not supported");
   m_off_surface[i] = true;
   triggered.push_back({i, on ? 1e-300 : -1e-300, g});
 }

 // The magnitude of a root function on the surface at (x, t): the residual plus
 // the rounding error of the terms of g, |g_x| |x| + |g_t| |t| times a few eps.
 double surface_noise(const RootEvent<State, Time>& e, const State& x, const Time& t) {
   return std::abs(scalar_value(e.func(x, t))) +
          16.0 * std::numeric_limits<double>::epsilon() * root_terms(e, x, t);
 }

 // The sum of the sizes of the terms of g at (x, t), |g_x| |x| + |g_t| |t|.
 double root_terms(const RootEvent<State, Time>& e, const State& x, const Time& t) {
   double m = 0.0;
   if (e.dg_dx) {
     State gx(x.size());
     e.dg_dx(x, t, gx);
     for (size_t j = 0; j < x.size(); ++j)
       m += std::abs(scalar_value(gx[j]) * scalar_value(x[j]));
   }
   if (e.dg_dt) m += std::abs(scalar_value(e.dg_dt(x, t)) * scalar_value(t));
   return m;
 }

 // Re-evaluates a mode after a jump, except on the switch surface: there the jump
 // left the root unchanged, and the mode is determined by the preceding crossing or
 // by leave_surface after the restart.
 void reread_mode(size_t i, const State& xs, const Time& ts) {
   const auto& e = m_root[i];
   const double t = scalar_value(ts);
   if (std::abs(t - m_switch_t[i]) < 1e-14) return;
   const double g = scalar_value(e.func(xs, ts));
   if (negligible(g, root_terms(e, xs, ts))) return;
   set_switch_mode(e.mode, mode_holds(g, e.closed));
 }

 // --------------------------------------------------------------------------
 // Apply root events with SFINAE-dispatched saltation correction
 // --------------------------------------------------------------------------

 bool apply_root_events(
     State& x_root, const State& x_before, const Time& t_root,
     const std::vector<TriggeredEvent>& triggered,
     std::vector<size_t>& fired)
 {
   bool has_terminal = false;
   for (const auto& te : triggered)
     if (m_root[te.index].terminal) { has_terminal = true; break; }

   auto at_surface = [this, &triggered](const State& xs, const auto& ts) {
     switch_after_roots(triggered, xs, Time(ts));
   };
   if constexpr (std::is_arithmetic_v<value_type>) {
     for (const auto& te : triggered) {
       size_t i = te.index;
       if (m_root[i].terminal) { fired[i]++; continue; }
       apply_event_action(x_root, x_before, t_root, m_root[i]);
       fired[i]++;
     }
     at_surface(x_root, t_root);
   } else {
     bool has_gradients = false;
     bool has_non_terminal = false;
     for (const auto& te : triggered) {
       if (m_root[te.index].terminal) continue;
       has_non_terminal = true;
       if (m_root[te.index].dg_dx && m_root[te.index].dg_dt) {
         has_gradients = true;
         break;
       }
     }

     if (has_non_terminal && has_gradients) {
       saltate_switches_apart(x_root, x_before, t_root, triggered);
     } else if (has_non_terminal) {
       for (const auto& te : triggered) {
         if (!m_root[te.index].terminal) {
           apply_event_action(x_root, x_before, t_root, m_root[te.index]);
         }
       }
       at_surface(x_root, t_root);
     }

     for (const auto& te : triggered) {
       fired[te.index]++;
     }
   }
   return has_terminal;
 }

 // Events triggered together share one dt* and one roundtrip, except when all
 // of them are switches: switches that coincide at the nominal parameters
 // separate under a parameter change, so each gets a separate saltation, in the
 // order triggered.
 void saltate_switches_apart(State& x_root, const State& x_before, const Time& t_root,
                             const std::vector<TriggeredEvent>& triggered) {
   std::vector<TriggeredEvent> apart;
   bool other = false;
   for (const auto& te : triggered) {
     const auto& e = m_root[te.index];
     if (e.terminal) continue;
     if (e.mode >= 0 && e.dg_dx && e.dg_dt) apart.push_back(te);
     else other = true;
   }
   if (other || apart.size() < 2) {
     saltate(x_root, x_before, t_root, triggered);
     return;
   }
   State xb = x_before;
   for (const auto& te : apart) {
     saltate(x_root, xb, t_root, std::vector<TriggeredEvent>{te});
     xb = x_root;
   }
 }

 void saltate(State& x, const State& x_before, const Time& t,
              const std::vector<TriggeredEvent>& triggered) {
   auto at_surface = [this, &triggered](const State& xs, const auto& ts) {
     switch_after_roots(triggered, xs, Time(ts));
   };
   saltation_root_analytical_batch(x, x_before, t, m_sys, m_root, triggered,
                                   at_surface);
 }

 // Sets the roots that just fired, and the switch whose slide just ended, to
 // zero on their surface, so that the crossing is not detected a second time.
 void mark_on_surface(std::vector<double>& last_val,
                      const std::vector<TriggeredEvent>& triggered) const {
   for (const auto& te : triggered) {
     last_val[te.index] = 0.0;
     const int k = m_root[te.index].slide_exit;
     if (k < 0) continue;
     for (size_t i = 0; i < m_root.size(); ++i)
       if (m_root[i].mode == k) last_val[i] = 0.0;
   }
 }

 static void core_no_mix() {
   throw std::runtime_error(
       "the state switches that slide at once have no Filippov mix of their "
       "branches that keeps the solution on all their surfaces");
 }

 // Switch k slides if both branches move onto the surface at (x, t).
 void enter_slide(int k, const State& x, const Time& t) {
   if constexpr (is_sliding_system<System>::value) {
     int off = 0, on = 0;
     m_sys.rate_signs(k, x, t, off, on);
     if (surface_choice(off, on) != surface_side::slide) return;
     set_sliding(k);
     if (!m_sys.mixable(x, t)) core_no_mix();
   } else {
     (void)k; (void)x; (void)t;
   }
 }

 // Applied at the start and at every restart, to the switches on their surface.
 void enter_slides_on_surface(const State& x, const Time& t) {
   if (!m_has_modes) return;
   for (size_t i = 0; i < m_root.size(); ++i) {
     const auto& e = m_root[i];
     if (e.mode < 0 || is_sliding(e.mode)) continue;
     if (!negligible(scalar_value(e.func(x, t)), root_terms(e, x, t))) continue;
     enter_slide(e.mode, x, t);
   }
 }

 // The modes after a crossing: a triggered switch takes the side the root
 // crossed to, and a reset among the events re-evaluates every other mode.
 void switch_after_roots(const std::vector<TriggeredEvent>& triggered,
                         const State& xs, const Time& ts) {
   if (!m_has_modes) return;
   bool jumped = false;
   for (const auto& te : triggered) {
     const auto& e = m_root[te.index];
     if (e.slide_exit >= 0) {
       set_switch_mode(e.slide_exit, e.exit_on);
     } else if (e.mode >= 0) {
       set_switch_mode(e.mode, te.last_val < 0.0);
       m_switch_t[te.index] = scalar_value(ts);
       enter_slide(e.mode, xs, ts);
     } else if (!e.terminal && e.state_index >= 0) jumped = true;
   }
   if (!jumped) return;
   for (size_t i = 0; i < m_root.size(); ++i) {
     const auto& e = m_root[i];
     if (e.mode < 0) continue;
     bool hit = false;
     for (const auto& te : triggered) hit = hit || te.index == i;
     if (!hit) reread_mode(i, xs, ts);
   }
 }

 // Whether a crossing writes a row before and after it: true only for a state
 // event. A switch writes none, a terminal root only the closing row.
 bool observes(const std::vector<TriggeredEvent>& triggered) const {
   for (const auto& te : triggered)
     if (m_root[te.index].mode < 0 && m_root[te.index].slide_exit < 0 &&
         !m_root[te.index].terminal) return true;
   return false;
 }

 void snapshot_modes(std::vector<signed char>& out) {
   if (m_has_modes && m_event_obs) out = switch_mode_snapshot();
 }

 // Sets the pointers of the note to the two snapshots; none for a model without
 // switches.
 void attach_modes(event_note<State>& e) const {
   if (!m_has_modes) return;
   e.modes_before = &m_modes_before;
   e.modes_after = &m_modes_after;
 }

 // An event moves the state to a different trajectory, so the step size is
 // re-estimated from the post-event state by the estimate used for the first
 // step. A multistep method also discards the history at this point.
 void recalibrate_dt(State& x, Time t, Time& dt) {
   if constexpr (!std::is_same_v<DtEstimator, no_dt_estimator>) {
     dt = m_dt_estimator(x, t);
   } else if constexpr (has_controlled_stepper_method<Stepper>::value) {
     dt = Time(odeint_utils::cppde_hin<value_type>(
         m_sys.first, x, t, m_t_final,
         m_st.controlled_stepper().atol(), m_st.controlled_stepper().rtol(),
         m_st.controlled_stepper().sens_err_con()));
   } else if constexpr (has_tolerances<Stepper>::value) {
     dt = Time(odeint_utils::cppde_hin<value_type>(
         m_sys.first, x, t, m_t_final, m_st.atol(), m_st.rtol(),
         m_st.sens_err_con()));
   }
 }

 void init_stepper_after_event(State& x, Time t, Time& dt) {
   m_bridge_pending = false;
   recalibrate_dt(x, t, dt);
   m_st.initialize(x, t, dt);
   if constexpr (::cppde::needs_restart_after_event_v<Stepper>) {
     State f0(x.size());
     m_sys.first(x, f0, t);
     m_st.controlled_stepper().stepper().initialize(x, t, f0, dt);
     m_st.controlled_stepper().reset_after_event(dt);
   } else if constexpr (has_controlled_stepper_method<Stepper>::value) {
     // The controller state and the recycled stage of a first-same-as-last
     // method belong to the trajectory before the restart.
     using Ctl = std::decay_t<decltype(m_st.controlled_stepper())>;
     if constexpr (has_reset_after_event<Ctl, Time>::value)
       m_st.controlled_stepper().reset_after_event(dt);
   }
 }

 template<class Checker>
 void reinit_after_event(
     State& x, const Time& t_event, Time& dt,
     Time& t_start, Time& t_end, State& x_at_start,
     std::vector<double>& last_val,
     std::vector<State>& last_state, std::vector<Time>& last_time,
     const std::vector<TriggeredEvent>& triggered,
     size_t& steps, Checker& checker,
     const State* x_before = nullptr, double t_before = 0.0)
 {
   init_stepper_after_event(x, t_event, dt);
   if (m_event_obs && x_before) {
     event_note<State> e;
     e.t = scalar_value(t_event); e.t_before = t_before;
     e.root = true; e.restart = true;
     e.dt_restart = scalar_value(dt);
     e.x_before = x_before; e.x_after = &x;
     e.triggered = &triggered;
     attach_modes(e);
     note_event(e);
   }
   // The restarted step is interpolated at t_start below.
   m_st.set_dense_demand(t_event, true, true);
   advance(steps, checker);

   t_start = m_st.previous_time();
   t_end = m_st.current_time();
   dt = m_st.current_time_step();
   checker.set_last_dt(scalar_value(t_end) - scalar_value(t_start));

   m_st.calc_state(t_start, x_at_start);
   for (size_t j = 0; j < m_root.size(); ++j) {
     last_val[j] = scalar_value(m_root[j].func(x_at_start, t_start));
     last_state[j] = x_at_start;
     last_time[j] = t_start;
   }
   // The step restarts on the surface of the events that just fired. The sign
   // of the round-off residual there would cause a second detection of the same
   // crossing.
   mark_on_surface(last_val, triggered);
 }

 // Whether t is the last output time up to a rounding error of t.
 bool at_final_time(const Time& t) const {
   const double tf = m_t_final;
   return m_dir * (tf - scalar_value(t)) <=
          2.0 * std::numeric_limits<double>::epsilon() * std::max(std::abs(tf), 1.0);
 }

 void eval_root_funcs(std::vector<double>& cv, const State& x, const Time& t) {
   for (size_t i = 0; i < m_root.size(); ++i)
     cv[i] = scalar_value(m_root[i].func(x, t));
 }

 // The reset alone, without the transport. It yields the state after the jump,
 // which determines the root conditions that switch.
 bool apply_fixed_events_plain(State& x, const Time& t) {
   const double tt = scalar_value(t);
   bool any = false;
   for (const auto& e : m_fixed)
     if (std::abs(scalar_value(e.time) - tt) < 1e-14) {
       apply_event_action_fixed(x, x, e);
       any = true;
     }
   return any;
 }

 // Fixed events at t and the root events switched on by their jump. A jump is
 // not a crossing, so every condition is evaluated on both sides and fires on a
 // change of sign, one per sweep. Terminal conditions are excluded.
 bool apply_fixed_events(State& x, const Time& t,
                         std::vector<size_t>& fired, size_t max_trigger)
 {
   m_switched.clear();
   if (m_root.empty())
     return apply_fixed_events_at_time(x, t, m_fixed, m_sys);

   // Called at every output time, so nothing is evaluated or copied unless a
   // reset is due at t.
   const double tt = scalar_value(t);
   bool here = false;
   for (const auto& e : m_fixed)
     if (std::abs(scalar_value(e.time) - tt) < 1e-14) { here = true; break; }
   if (!here) return false;

   std::vector<double> before(m_root.size());
   eval_root_funcs(before, x, t);

   // Which conditions switch depends on the scalar states only, and the
   // transported jump has the same scalar part as the plain one.
   State probe = x;
   apply_fixed_events_plain(probe, t);

   std::vector<size_t> order;
   std::vector<double> after(m_root.size());
   std::vector<size_t> count = fired;
   for (size_t sweep = 0; sweep <= m_root.size(); ++sweep) {
     eval_root_funcs(after, probe, t);
     size_t pick = m_root.size();
     for (size_t i = 0; i < m_root.size(); ++i)
       if (!m_root[i].terminal && m_root[i].mode < 0 && m_root[i].slide_exit < 0 &&
           count[i] < max_trigger &&
           !std::isnan(before[i]) && root_crossed(before[i], after[i])) { pick = i; break; }
     before = after;
     if (pick == m_root.size()) break;
     order.push_back(pick);
     count[pick]++;
     apply_event_action(probe, probe, t, m_root[pick]);
   }

   // The jump can move the state across a switch, so the modes are evaluated at
   // the state after the jump, before f is evaluated on the far side.
   auto at_surface = [&](State& xs, const auto& ts) {
     const Time t_surface(ts);
     for (size_t i : order) apply_event_action(xs, xs, t_surface, m_root[i]);
     if (!m_has_modes) return;
     for (size_t i = 0; i < m_root.size(); ++i)
       if (m_root[i].mode >= 0) reread_mode(i, xs, t_surface);
     enter_slides_on_surface(xs, t_surface);
   };
   apply_fixed_events_at_time(x, t, m_fixed, m_sys, at_surface);
   for (size_t i : order) fired[i]++;
   m_switched = order;
   return true;
 }

public:
 // ========================================================================
 // Controlled stepper
 // ========================================================================
 template<class Obs, class Checker>
 size_t process_controlled(
     state_type& x, const std::vector<Time>& times, Time dt,
     Obs& obs_raw, Checker& checker, double root_tol, size_t max_trigger)
 {
   auto& prof = get_profiler();
   auto obs = [&](const auto& x_, const auto& t_) {
     auto _tp = prof.timer(cppde::prof_cat::observer);
     obs_raw(x_, t_);
   };

   size_t steps = 0;
   auto it = times.begin();
   const auto end = times.end();
   Time t = *it;
   m_t_final = scalar_value(times.back());

   std::vector<size_t> fired(m_root.size(), 0);
   init_switch_modes(m_root, x, t);
   enter_slides_on_surface(x, t);
   m_switch_t.assign(m_root.size(), std::numeric_limits<double>::quiet_NaN());
   if (apply_fixed_events(x, t, fired, max_trigger)) {
     recalibrate_dt(x, t, dt);
     reset_stepper_unified(m_st, x, t, dt);
   }

   obs(x, t); ++it;
   if (it == end) return 0;

   std::vector<double> last_val(m_root.size(), std::numeric_limits<double>::quiet_NaN());
   std::vector<State>  last_state(m_root.size(), x);
   std::vector<Time>   last_time(m_root.size(), t);
   std::vector<TriggeredEvent> triggered;
   triggered.reserve(m_root.size());
   std::vector<double> curr_val(m_root.size());
   read_mode_roots(last_val, x, t);
   m_dir = m_t_final >= scalar_value(times.front()) ? 1.0 : -1.0;

   while (it != end) {
     Time t_target = *it;
     double t_target_s = scalar_value(t_target);

     while (scalar_value(t) < t_target_s - 1e-14) {
       double rem = t_target_s - scalar_value(t);
       Time dt_step = (scalar_value(dt) < rem) ? dt : Time(rem);
       auto result = m_st.try_step(m_sys, x, t, dt_step);

       if (result == success) {
         ++steps; checker(); checker.reset(); dt = dt_step;
         checker.set_last_order(get_stepper_order(m_st));
         checker.set_last_dt(scalar_value(dt_step));

         if (m_termination && m_termination(x, t)) {
           obs(x, t); return steps;
         }

         eval_root_funcs(curr_val, x, t);
         check_root_triggers(triggered, last_val, curr_val, fired, max_trigger,
                             last_state, last_time);

         if (!triggered.empty()) {
           localize_cluster_controlled(triggered, last_state, last_time, x, t,
                                       root_tol, checker);

           const bool rows = observes(triggered);
           State x_before = x;
           Time t_before = t - Time(1e-15);
           if (rows) obs(x_before, t_before);

           State x_after = x;
           if (apply_root_events(x_after, x, t, triggered, fired)) {
             obs(x_after, t); x = x_after; return steps;
           }
           if (rows) obs(x_after, t);
           x = x_after;
           recalibrate_dt(x, t, dt);
           reset_stepper_unified(m_st, x, t, dt);

           // As in the dense loop: every root is evaluated where the step
           // restarts, and those that just fired are set to zero, so a root of
           // the same step that crosses later is still detected.
           for (size_t j = 0; j < m_root.size(); ++j) {
             last_val[j] = scalar_value(m_root[j].func(x, t));
             last_state[j] = x; last_time[j] = t;
           }
           mark_on_surface(last_val, triggered);
         } else {
           for (size_t i = 0; i < m_root.size(); ++i) {
             last_val[i] = curr_val[i]; last_state[i] = x; last_time[i] = t;
           }
         }
       } else {
         checker(); dt = dt_step;
       }
     }

     // A crossing can move t a few doubles past the output time.
     if (scalar_value(t) < t_target_s) t = t_target;
     if (apply_fixed_events(x, t_target, fired, max_trigger)) {
       obs(x, t_target);
       recalibrate_dt(x, t, dt);
       reset_stepper_unified(m_st, x, t, dt);
       for (size_t j = 0; j < m_root.size(); ++j) {
         last_val[j] = std::numeric_limits<double>::quiet_NaN();
         last_state[j] = x; last_time[j] = t; fired[j] = 0;
       }
       read_mode_roots(last_val, x, t);
     } else { obs(x, t_target); }
     ++it;
   }
   return steps;
 }

 // ========================================================================
 // Dense output stepper
 // ========================================================================
 template<class Obs, class Checker>
 size_t process_dense(
     state_type& x, const std::vector<Time>& times, Time dt,
     Obs& obs_raw, Checker& checker, double root_tol, size_t max_trigger)
 {
   auto& prof = get_profiler();
   auto obs = [&](const auto& x_, const auto& t_) {
     auto _tp = prof.timer(cppde::prof_cat::observer);
     obs_raw(x_, t_);
   };

   size_t steps = 0;
   auto it = times.begin(); auto end = times.end();
   m_t_final = scalar_value(times.back());

   std::vector<size_t> fired(m_root.size(), 0);
   init_switch_modes(m_root, x, *it);
   enter_slides_on_surface(x, *it);
   m_switch_t.assign(m_root.size(), std::numeric_limits<double>::quiet_NaN());
   {
     State x_pre;
     if (m_event_obs) x_pre = x;
     snapshot_modes(m_modes_before);
     if (apply_fixed_events(x, *it, fired, max_trigger)) {
       snapshot_modes(m_modes_after);
       recalibrate_dt(x, *it, dt);
       m_st.initialize(x, *it, dt);
       // No restart note: the start of the trajectory is initialized below, and
       // the reverse mode takes it from the first checkpoint.
       event_note<State> e;
       e.t = e.t_before = scalar_value(*it);
       e.x_before = &x_pre; e.x_after = &x;
       e.switched = &m_switched;
       attach_modes(e);
       note_event(e);
     }
   }
   obs(x, *it); ++it;
   if (it == end) return 0;

   const bool fwd = scalar_value(dt) >= 0.0;
   const bool dense_always = !m_root.empty() || static_cast<bool>(m_termination);
   m_dir = scalar_value(times.back()) >= scalar_value(times.front()) ? 1.0 : -1.0;

   m_st.initialize(x, times.front(), dt);
   m_st.set_dense_demand(*it, dense_always, fwd);
   advance(steps, checker);

   Time t_start = m_st.previous_time();
   Time t_end = m_st.current_time();
   dt = m_st.current_time_step();
   checker.set_last_dt(scalar_value(t_end) - scalar_value(t_start));

   // x_at_start is read by root localization and the termination
   // predicate only.
   const bool track_bracket = dense_always;

   State x_at_start(x.size());
   if (track_bracket) m_st.calc_state(t_start, x_at_start);

   if (m_termination) {
     State x_check(x.size());
     m_st.calc_state(t_end, x_check);
     if (m_termination(x_check, t_end)) {
       obs(x_check, t_end); x = x_check; return steps;
     }
   }

   std::vector<double> last_val(m_root.size());
   std::vector<State>  last_state(m_root.size(), x_at_start);
   std::vector<Time>   last_time(m_root.size(), t_start);
   for (size_t i = 0; i < m_root.size(); ++i)
     last_val[i] = scalar_value(m_root[i].func(x_at_start, t_start));

   std::vector<TriggeredEvent> triggered;
   triggered.reserve(m_root.size());
   std::vector<double> curr_val(m_root.size());

   while (it != end) {
     while (!less_eq_with_sign(*it, t_end, dt)) {
       if (track_bracket) m_st.calc_state(t_end, x);
       eval_root_funcs(curr_val, x, t_end);
       check_root_triggers(triggered, last_val, curr_val, fired, max_trigger,
                             last_state, last_time);

       if (!triggered.empty()) {
         State x_root = x_at_start; Time t_root = t_start;
         localize_cluster_dense(triggered, last_time, t_end, root_tol, x_root, t_root);
         const bool rows = observes(triggered);
         State x_before = x_root;
         Time t_before = t_root - Time(1e-15);
         if (rows) obs(x_before, t_before);
         snapshot_modes(m_modes_before);
         if (apply_root_events(x_root, x_before, t_root, triggered, fired)) {
           obs(x_root, t_root); x = x_root; return steps;
         }
         snapshot_modes(m_modes_after);
         if (rows) obs(x_root, t_root);
         x = x_root;
         reinit_after_event(x, t_root, dt, t_start, t_end, x_at_start,
                            last_val, last_state, last_time, triggered,
                            steps, checker, &x_before, scalar_value(t_root));
         continue;
       }

       for (size_t i = 0; i < m_root.size(); ++i) {
         last_val[i] = curr_val[i]; last_state[i] = x; last_time[i] = t_end;
       }

       if (m_termination) {
         m_st.calc_state(t_end, x);
         if (m_termination(x, t_end)) {
           obs(x, t_end); return steps;
         }
       }

       m_st.set_dense_demand(*it, dense_always, fwd);
       advance(steps, checker);
       t_start = m_st.previous_time(); t_end = m_st.current_time();
       dt = m_st.current_time_step();
       checker.set_last_dt(scalar_value(t_end) - scalar_value(t_start));
       if (track_bracket) m_st.calc_state(t_start, x_at_start);
       for (size_t j = 0; j < m_root.size(); ++j) {
         last_val[j] = scalar_value(m_root[j].func(x_at_start, t_start));
         last_state[j] = x_at_start; last_time[j] = t_start;
       }
     }

     while (it != end && less_eq_with_sign(*it, t_end, dt)) {
       Time t_eval = *it;
       if (scalar_value(t_eval) < scalar_value(t_start)) {
         m_st.calc_state(t_start, x); obs(x, t_eval); ++it; continue;
       }
       Time t_eval_s = Time(scalar_value(t_eval));
       m_st.calc_state(t_eval_s, x);
       eval_root_funcs(curr_val, x, t_eval);
       check_root_triggers(triggered, last_val, curr_val, fired, max_trigger,
                             last_state, last_time);

       if (!triggered.empty()) {
         State x_root = last_state[triggered[0].index];
         Time t_root = last_time[triggered[0].index];
         localize_cluster_dense(triggered, last_time, t_eval, root_tol, x_root, t_root);
         const bool rows = observes(triggered);
         State x_before = x_root;
         Time t_before = t_root - Time(1e-15);
         if (rows && std::abs(scalar_value(t_eval) - scalar_value(t_before)) >= 1e-14)
           obs(x_before, t_before);
         snapshot_modes(m_modes_before);
         if (apply_root_events(x_root, x_before, t_root, triggered, fired)) {
           if (std::abs(scalar_value(t_eval) - scalar_value(t_root)) >= 1e-14)
             obs(x_root, t_root);
           x = x_root; return steps;
         }
         snapshot_modes(m_modes_after);
         if (rows && std::abs(scalar_value(t_eval) - scalar_value(t_root)) >= 1e-14)
           obs(x_root, t_root);
         x = x_root;
         // An event at the last output time leaves no interval for a restarted
         // step: the remaining outputs are evaluated at the state after the
         // event.
         if (at_final_time(t_root)) {
           for (; it != end; ++it) {
             apply_fixed_events(x, *it, fired, max_trigger);
             obs(x, *it);
           }
           return steps;
         }
         reinit_after_event(x, t_root, dt, t_start, t_end, x_at_start,
                            last_val, last_state, last_time, triggered,
                            steps, checker, &x_before, scalar_value(t_root));
         break;
       }

       State x_pre;
       if (m_event_obs) x_pre = x;
       snapshot_modes(m_modes_before);
       bool fef = apply_fixed_events(x, t_eval, fired, max_trigger);
       if (fef) snapshot_modes(m_modes_after);
       obs(x, t_eval); ++it;

       if (fef) {
         init_stepper_after_event(x, t_eval_s, dt);
         if (m_event_obs) {
           event_note<State> e;
           e.t = e.t_before = scalar_value(t_eval);
           e.restart = true;
           e.dt_restart = scalar_value(dt);
           e.x_before = &x_pre; e.x_after = &x;
           e.switched = &m_switched;
           attach_modes(e);
           note_event(e);
         }
         // The restarted step is interpolated at t_start below.
         m_st.set_dense_demand(t_eval_s, true, fwd);
         advance(steps, checker);
         t_start = m_st.previous_time(); t_end = m_st.current_time();
         dt = m_st.current_time_step();
         checker.set_last_dt(scalar_value(t_end) - scalar_value(t_start));
         State x_ns = x; m_st.calc_state(t_start, x_ns);
         for (size_t j = 0; j < m_root.size(); ++j) {
           last_val[j] = scalar_value(m_root[j].func(x_ns, t_start));
           last_state[j] = x_ns; last_time[j] = t_start; fired[j] = 0;
         }
         break;
       }
       for (size_t i = 0; i < m_root.size(); ++i) {
         last_val[i] = curr_val[i]; last_state[i] = x; last_time[i] = t_eval;
       }
     }
   }
   return steps;
 }

private:
 // --------------------------------------------------------------------------
 // One accepted step of the dense stepper. A stall at a jump of the right-hand
 // side in t is bridged; the bridge is not a step and stores no checkpoint, and
 // the stepper restarts past it before the next step. A stall without a jump
 // ahead restarts the stepper in place: the history may still contain the
 // right-hand side from before a jump that a step has crossed.
 // --------------------------------------------------------------------------
 template<class Checker>
 void advance(size_t& steps, Checker& checker) {
   if (m_bridge_pending)
     restart_crossing(m_bridge_t0, m_bridge_x0);
   limit_to_cap();
   for (;;) {
     try {
       m_st.do_step(m_sys);
       ++steps; note_step();
       break;
     } catch (const step_size_stall& e) {
       if (bridge_time_jump(e.failed_step())) break;
       const double t0 = scalar_value(m_st.current_time());
       // Once per point of time, so a stall with another cause still aborts.
       if (t0 == m_restarted_at) throw;
       m_restarted_at = t0;
       const State x0 = m_st.current_state();
       restart_crossing(t0, x0);
     }
   }
   checker(); checker.reset();
   checker.set_last_order(get_stepper_order(m_st));
 }

 // Searches f(., x) for a jump within the failed step, with x fixed at the
 // state where the stepper stalled. False if there is no such jump.
 bool bridge_time_jump(double h) {
   if constexpr (has_bridge<Stepper, State, Time>::value) {
     const double t0 = scalar_value(m_st.current_time());
     const State& x0 = m_st.current_state();
     State f0(x0.size());
     m_sys.first(x0, f0, Time(t0));
     const double t1 = locate_time_jump(x0, f0, t0, h);
     if (std::isnan(t1)) return false;
     bridge_to(x0, f0, t0, t1);
     return true;
   } else {
     (void)h;
     return false;
   }
 }

 // Limits the next step to the step-size bound of a refined run, if one is set.
 void limit_to_cap() {
   if constexpr (has_limit_step<Stepper, Time>::value) {
     const double t0 = scalar_value(m_st.current_time());
     if (const step_limits* lim = step_limit_sink()) {
       const double c = lim->cap(t0, m_dir);
       if (std::isfinite(c) && c > 0.0) m_st.limit_step(Time(t0 + m_dir * c));
     }
   }
 }

 // Extends the state linearly with slope f0 from (t0, x0) to t1, where the next
 // advance restarts the stepper.
 void bridge_to(const State& x0, const State& f0, double t0, double t1) {
   if constexpr (has_bridge<Stepper, State, Time>::value) {
     m_bridge_x0 = x0;
     m_bridge_t0 = t0;
     State x1 = m_bridge_x0;
     for (size_t i = 0; i < x1.size(); ++i) x1[i] += f0[i] * (t1 - t0);
     m_st.bridge(x1, Time(t1));
     m_bridge_pending = true;
   } else {
     (void)x0; (void)f0; (void)t0; (void)t1;
   }
 }

 // The first double in (t0, t0 + h] from which on f(., x0) differs from f0 by
 // more than the error test tolerates for a step of size h, NaN if there is
 // none. The difference is measured in the norm of the error test. A jump has
 // to occur between two adjacent doubles, which a continuous f does not show at
 // this h.
 double locate_time_jump(const State& x0, const State& f0, double t0, double h) {
   const double nan = std::numeric_limits<double>::quiet_NaN();
   const size_t n = x0.size();
   if (n == 0 || !(std::abs(h) > 0.0)) return nan;
   double atol, rtol;
   if constexpr (has_controlled_stepper_method<Stepper>::value) {
     atol = m_st.controlled_stepper().atol();
     rtol = m_st.controlled_stepper().rtol();
   } else {
     atol = m_st.atol();
     rtol = m_st.rtol();
   }
   std::vector<double> w(n);
   for (size_t i = 0; i < n; ++i)
     w[i] = std::abs(h) / (atol + rtol * std::abs(scalar_value(x0[i])));
   State f(n), f_lo(n);
   auto jump = [&](double t, const State& ref) {
     m_sys.first(x0, f, Time(t));
     double sum = 0.0;
     for (size_t i = 0; i < n; ++i) {
       const double d = (scalar_value(f[i]) - scalar_value(ref[i])) * w[i];
       sum += d * d;
     }
     return std::sqrt(sum / static_cast<double>(n));
   };
   double lo = t0;
   double hi = t0 + h;
   if (hi == lo)
     hi = std::nextafter(lo, h > 0.0 ? std::numeric_limits<double>::infinity()
                                     : -std::numeric_limits<double>::infinity());
   if (!(jump(hi, f0) > 1.0)) return nan;
   for (;;) {
     const double mid = lo + 0.5 * (hi - lo);
     if (mid == lo || mid == hi) break;
     if (jump(mid, f0) > 1.0) hi = mid; else lo = mid;
   }
   m_sys.first(x0, f_lo, Time(lo));
   return jump(hi, f_lo) > 0.5 ? hi : nan;
 }

 // Restarts the stepper at the current state and records the restart for the
 // reverse mode as a crossing that began at (t_before, x_before).
 void restart_crossing(double t_before, const State& x_before) {
   State x = m_st.current_state();
   const Time t = m_st.current_time();
   Time dt = m_st.current_time_step();
   init_stepper_after_event(x, t, dt);
   if (m_event_obs) {
     event_note<State> e;
     e.t = scalar_value(t); e.t_before = t_before;
     e.restart = true; e.crossing = true;
     e.dt_restart = scalar_value(dt);
     e.x_before = &x_before; e.x_after = &x;
     note_event(e);
   }
 }

 // Localization tolerance of a root. The switch time is not specified by the caller
 // and enters the state through the jump of f, so a switch is localized to a few
 // doubles independently of root_tol.
 double root_tol_for(size_t idx, double tol, double t) const {
   if (m_root[idx].mode < 0) return tol;
   return std::min(tol, 1e-13 * std::max(1.0, std::abs(t)));
 }

 // Localizes the roots of `triggered` on the dense output, each from the lower
 // end of the bracket. Those at the earliest root, within the root tolerance,
 // are retained; a later one crosses after the restart and is detected again
 // there.
 void localize_cluster_dense(std::vector<TriggeredEvent>& triggered,
                             const std::vector<Time>& lo_time, Time t_hi,
                             double tol, State& x_root, Time& t_root) {
   std::vector<double> at(triggered.size());
   double best = 0.0;
   for (size_t k = 0; k < triggered.size(); ++k) {
     const auto& te = triggered[k];
     State xk = x_root;
     Time tk = lo_time[te.index];
     localize_root_dense(te.index, xk, tk, t_hi, te.last_val, te.curr_val,
                         root_tol_for(te.index, tol, scalar_value(t_hi)));
     at[k] = scalar_value(tk);
     if (k > 0 && m_dir * (at[k] - best) >= 0.0) continue;
     best = at[k]; x_root = xk; t_root = tk;
   }
   keep_cluster(triggered, at, best, tol);
 }

 // The same for the controlled loop, which localizes by repeating the step from
 // the lower end of each bracket; x and t end at the earliest root.
 template<class Checker>
 void localize_cluster_controlled(std::vector<TriggeredEvent>& triggered,
                                  const std::vector<State>& lo_state,
                                  const std::vector<Time>& lo_time,
                                  State& x, Time& t, double tol, Checker& checker) {
   std::vector<double> at(triggered.size());
   double best = 0.0;
   const State x_hi = x;
   const Time t_hi = t;
   for (size_t k = 0; k < triggered.size(); ++k) {
     const auto& te = triggered[k];
     State xl = lo_state[te.index], xh = x_hi;
     Time tl = lo_time[te.index], th = t_hi;
     localize_root_controlled(te.index, xl, tl, xh, th, te.last_val, te.curr_val,
                              root_tol_for(te.index, tol, scalar_value(t_hi)),
                              checker);
     at[k] = scalar_value(th);
     if (k > 0 && m_dir * (at[k] - best) >= 0.0) continue;
     best = at[k]; x = xh; t = th;
   }
   keep_cluster(triggered, at, best, tol);
 }

 void keep_cluster(std::vector<TriggeredEvent>& triggered,
                   const std::vector<double>& at, double best, double tol) {
   if (triggered.size() < 2) return;
   std::vector<TriggeredEvent> kept;
   for (size_t k = 0; k < triggered.size(); ++k)
     if (std::abs(at[k] - best) <= root_tol_for(triggered[k].index, tol, best))
       kept.push_back(triggered[k]);
   triggered.swap(kept);
 }

 // Re-evaluates the switch roots at (x, t), where the loop restarts.
 void read_mode_roots(std::vector<double>& last_val, const State& x, const Time& t) {
   for (size_t i = 0; i < m_root.size(); ++i)
     if (m_root[i].mode >= 0) last_val[i] = scalar_value(m_root[i].func(x, t));
 }

 template<class Checker>
 void localize_root_controlled(
     size_t idx, State& x_lo, Time& t_lo, State& x_hi, Time& t_hi,
     double g_lo, double g_hi, double tol, Checker& checker)
 {
   for (int iter = 0; iter < 50; ++iter) {
     double dti = scalar_value(t_hi) - scalar_value(t_lo);
     if (dti < tol) break;
     double alpha = std::max(0.1, std::min(0.9, -g_lo / (g_hi - g_lo)));
     Time t_mid = t_lo + Time(alpha * dti);
     State x_mid = x_lo; Time t_tmp = t_lo; Time dt_tmp = t_mid - t_lo;
     while (scalar_value(t_tmp) < scalar_value(t_mid) - 1e-15) {
       double r = scalar_value(t_mid) - scalar_value(t_tmp);
       Time sd = (scalar_value(dt_tmp) < r) ? dt_tmp : Time(r);
       if (m_st.try_step(m_sys, x_mid, t_tmp, sd) == success) {
         checker(); checker.reset();
       }
       dt_tmp = sd;
     }
     double g_mid = scalar_value(m_root[idx].func(x_mid, t_mid));
     // An exact zero is the root. Moving the lower end onto it and continuing
     // would step past it and lose the bracket.
     if (g_mid == 0.0) { x_lo = x_mid; t_lo = t_mid; break; }
     if ((g_lo < 0.0) != (g_mid < 0.0)) { x_hi = x_mid; t_hi = t_mid; g_hi = g_mid; }
     else { x_lo = x_mid; t_lo = t_mid; g_lo = g_mid; }
   }
   x_hi = x_lo; t_hi = t_lo;
 }

 void localize_root_dense(
     size_t idx, State& x_root, Time& t_root, Time t_hi,
     double g_lo, double g_hi, double tol)
 {
   Time t_lo = t_root;
   if (g_hi == 0.0) t_lo = t_hi;
   for (int iter = 0; iter < 50; ++iter) {
     double dti = scalar_value(t_hi) - scalar_value(t_lo);
     if (dti < tol) break;
     double alpha = std::max(0.1, std::min(0.9, -g_lo / (g_hi - g_lo)));
     Time t_mid = t_lo + Time(alpha * dti);
     State x_mid(x_root.size()); m_st.calc_state(t_mid, x_mid);
     double g_mid = scalar_value(m_root[idx].func(x_mid, t_mid));
     // An exact zero is the root. Moving the lower end onto it and continuing
     // would step past it and lose the bracket.
     if (g_mid == 0.0) { t_lo = t_mid; break; }
     if ((g_lo < 0.0) != (g_mid < 0.0)) { t_hi = t_mid; g_hi = g_mid; }
     else { t_lo = t_mid; g_lo = g_mid; x_root = x_mid; t_root = t_mid; }
   }
   m_st.calc_state(t_lo, x_root); t_root = t_lo;
 }

 Stepper& m_st; System& m_sys;
 const std::vector<FixedEvent<State, value_type>>& m_fixed;
 const std::vector<RootEvent<State, Time>>& m_root;
 DtEstimator m_dt_estimator;
 TerminationFunc m_termination;
 StepObserver m_step_obs;
 EventObserver m_event_obs;
 // Root conditions switched on by the last fixed jump, referenced by the event
 // note.
 std::vector<size_t> m_switched;
 // Whether any root is a state switch, and the modes around the last jump.
 bool m_has_modes = false;
 std::vector<signed char> m_modes_before, m_modes_after;
 // Per switch: whether the mode was last set on leaving the surface, see
 // leave_surface().
 std::vector<bool> m_off_surface;
 std::vector<double> m_switch_t;   // when each switch last flipped

 // A bridge over a jump in t whose restart is pending, and the start of the
 // bridge.
 bool   m_bridge_pending = false;
 double m_bridge_t0 = 0.0;
 State  m_bridge_x0;
 // The direction of integration of the running loop, +1 or -1.
 double m_dir = 1.0;
 // Time of the last restart after a stall without a jump ahead.
 double m_restarted_at = std::numeric_limits<double>::quiet_NaN();

 void note_step() { if (m_step_obs) m_step_obs(); }

 void note_event(const event_note<State>& e) { if (m_event_obs) m_event_obs(e); }

 // Integration endpoint, set at the start of process_{controlled,dense}.
 // Used as the upper-bound hint for cppde_hin when re-estimating the
 // initial step size after an event restart on multistep methods.
 double m_t_final = 0.0;
};

} // namespace detail
} // namespace cppde

#endif // CPPDE_EVENT_ENGINE_HPP
