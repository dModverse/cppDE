/*
 Event-aware integration at specified times.

 The public entry points. The event types, the transport across a discontinuity
 and the two integration loops are defined in the headers included below; the
 names exported from cppde:: are listed at the end of this file.

 The integrate_times signature follows Boost.Odeint by Karsten Ahnert, Mario
 Mulansky, and Christoph Koke (2011-2015), distributed under the Boost
 Software License, Version 1.0.

 Modified work: Copyright (C) 2026 Simon Beyer
 */

#ifndef CPPDE_INTEGRATE_TIMES_HPP
#define CPPDE_INTEGRATE_TIMES_HPP

#include <functional>
#include <vector>

#include <cppde/cppde_events.hpp>
#include <cppde/cppde_saltation.hpp>
#include <cppde/cppde_event_engine.hpp>
#include <cppde/cppde_sliding.hpp>
#include <cppde/cppde_step_checker.hpp>
#include <cppde/cppde_stepper_traits.hpp>

namespace cppde {
namespace detail {

// The termination predicate depends on State and Time, which are already
// deduced from the earlier arguments. Blocking deduction here allows a caller
// to pass nullptr, or the arguments after it, without an explicit
// std::function.
template<class T> struct undeduced { using type = T; };
template<class T> using undeduced_t = typename undeduced<T>::type;

// ============================================================================
// Public API
// ============================================================================

template<class Stepper, class System, class State,
        class TimeIterator, class Time, class Observer,
        class DtEstimator = no_dt_estimator>
size_t integrate_times(
   Stepper& stepper, System system, State& x,
   TimeIterator t_begin, TimeIterator t_end, Time dt, Observer obs,
   const std::vector<FixedEvent<State, typename State::value_type>>& fixed,
   const std::vector<RootEvent<State, Time>>& root,
   StepChecker& checker, double root_tol = 1e-8, size_t max_trigger_root = 1,
   DtEstimator dt_est = DtEstimator(),
   undeduced_t<std::function<bool(const State&, const Time&)>> termination = nullptr)
{
 // A single solve keeps the BLAS thread count of the caller unless a second
 // OpenMP runtime is loaded, see cppde_blas_threads.hpp; every stepper uses
 // this overload.
 cppde::detail::serial_blas_scope _cppde_blas_guard(cppde::detail::foreign_openmp_runtime());
 // Only the fixed events inside the window of the grid fire, see
 // cppde_event_window.hpp; the others are not applied and add no row.
 std::vector<FixedEvent<State, typename State::value_type>> kept;
 const auto& fires = fixed_events_in_window(t_begin, t_end, fixed, kept);
 auto times = merge_user_and_event_times<Time>(t_begin, t_end, fires);
 auto slider = make_sliding_system(system, root);
 EventEngine<Stepper, decltype(slider), State, Time, DtEstimator> eng(
     stepper, slider, fires, slider.roots(), std::move(dt_est));
 if (termination) eng.set_termination(std::move(termination));
 try {
   size_t steps = eng.process_controlled(x, times, dt, obs, checker, root_tol, max_trigger_root);
   transfer_stepper_diagnostics(stepper, checker);
   return steps;
 } catch (...) {
   transfer_stepper_diagnostics(stepper, checker);
   throw;
 }
}

template<class Stepper, class System, class State,
        class TimeIterator, class Time, class Observer,
        class DtEstimator = no_dt_estimator>
size_t integrate_times_dense(
   Stepper& stepper, System system, State& x,
   TimeIterator t_begin, TimeIterator t_end, Time dt, Observer obs,
   const std::vector<FixedEvent<State, typename State::value_type>>& fixed,
   const std::vector<RootEvent<State, Time>>& root,
   StepChecker& checker, double root_tol = 1e-8, size_t max_trigger_root = 1,
   DtEstimator dt_est = DtEstimator(),
   undeduced_t<std::function<bool(const State&, const Time&)>> termination = nullptr,
   std::function<void()> step_obs = nullptr,
   undeduced_t<std::function<void(const event_note<State>&)>> event_obs = nullptr)
{
 // A single solve keeps the BLAS thread count of the caller unless a second
 // OpenMP runtime is loaded, see cppde_blas_threads.hpp; every stepper uses
 // this overload.
 cppde::detail::serial_blas_scope _cppde_blas_guard(cppde::detail::foreign_openmp_runtime());
 // Only the fixed events inside the window of the grid fire, see
 // cppde_event_window.hpp; the others are not applied and add no row.
 std::vector<FixedEvent<State, typename State::value_type>> kept;
 const auto& fires = fixed_events_in_window(t_begin, t_end, fixed, kept);
 auto times = merge_user_and_event_times<Time>(t_begin, t_end, fires);
 auto slider = make_sliding_system(system, root);
 EventEngine<Stepper, decltype(slider), State, Time, DtEstimator> eng(
     stepper, slider, fires, slider.roots(), std::move(dt_est));
 if (termination) eng.set_termination(std::move(termination));
 // The reverse mode's checkpoint collector; see cppde_reverse_trajectory.hpp.
 if (step_obs) eng.set_step_observer(std::move(step_obs));
 if (event_obs) eng.set_event_observer(std::move(event_obs));
 try {
   size_t steps = eng.process_dense(x, times, dt, obs, checker, root_tol, max_trigger_root);
   transfer_stepper_diagnostics(stepper, checker);
   return steps;
 } catch (...) {
   transfer_stepper_diagnostics(stepper, checker);
   throw;
 }
}

} // namespace detail

using detail::FixedEvent;
using detail::RootEvent;
using detail::EventMethod;
using detail::integrate_times;
using detail::integrate_times_dense;
using detail::make_steady_state_termination;

} // namespace cppde

#endif // CPPDE_INTEGRATE_TIMES_HPP
