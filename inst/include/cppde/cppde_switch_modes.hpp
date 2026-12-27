/*
 Modes of the state switches of the right-hand side.

 A comparison in the model that depends on a state is represented by a mode, one
 boolean per switch. The generated right-hand side, the Jacobian and all
 derivative code read the mode instead of the comparison. The integration loops
 locate the root of the comparison's argument and set the mode there, see
 cppde_event_engine.hpp; between two roots f is smooth in x.

 The generated solve sets the modes per thread, since a batch runs several
 solves at once. Plain types and independent of R.

 Copyright (C) 2026 Simon Beyer
 */

#ifndef CPPDE_SWITCH_MODES_HPP
#define CPPDE_SWITCH_MODES_HPP

#include <cstddef>
#include <vector>

namespace cppde {

struct switch_modes {
  signed char* m = nullptr;
  std::size_t  n = 0;
};

// Storage from which the generated code reads the modes of the running solve.
// Trivially destructible, see cppde_tls.hpp.
inline switch_modes& switch_mode_sink() {
  thread_local switch_modes s;
  return s;
}

struct switch_mode_scope {
  switch_modes prev;
  switch_mode_scope(signed char* m, std::size_t n) : prev(switch_mode_sink()) {
    switch_mode_sink() = switch_modes{m, n};
  }
  ~switch_mode_scope() { switch_mode_sink() = prev; }
  switch_mode_scope(const switch_mode_scope&) = delete;
  switch_mode_scope& operator=(const switch_mode_scope&) = delete;
};

// Mode k of the running solve. A sliding mode evaluates to true; the sliding
// right-hand side sets either value while it evaluates a branch.
inline bool switch_mode(int k) { return switch_mode_sink().m[k] != 0; }

// The value of a mode that slides along the switching surface.
constexpr signed char sliding_mode = 2;

namespace detail {

// A mode holds where the comparison argument is positive, or zero for a non-strict
// comparison.
inline bool mode_holds(double g, bool closed) {
  return g > 0.0 || (closed && g == 0.0);
}

inline void set_switch_mode(int k, bool on) {
  switch_mode_sink().m[k] = on ? 1 : 0;
}

inline bool is_sliding(int k) { return switch_mode_sink().m[k] == sliding_mode; }

inline void set_sliding(int k) { switch_mode_sink().m[k] = sliding_mode; }

// The first switch that slides, -1 for none.
inline int sliding_switch() {
  const switch_modes& s = switch_mode_sink();
  for (std::size_t k = 0; k < s.n; ++k)
    if (s.m[k] == sliding_mode) return static_cast<int>(k);
  return -1;
}

// The switches that slide, in order.
inline std::vector<int> sliding_switches() {
  const switch_modes& s = switch_mode_sink();
  std::vector<int> out;
  for (std::size_t k = 0; k < s.n; ++k)
    if (s.m[k] == sliding_mode) out.push_back(static_cast<int>(k));
  return out;
}

// The current modes, empty for a model without any.
inline std::vector<signed char> switch_mode_snapshot() {
  const switch_modes& s = switch_mode_sink();
  return std::vector<signed char>(s.m, s.m + s.n);
}

// Restores a snapshot; an empty one leaves the modes unchanged.
inline void use_switch_modes(const std::vector<signed char>& v) {
  const switch_modes& s = switch_mode_sink();
  for (std::size_t i = 0; i < v.size() && i < s.n; ++i) s.m[i] = v[i];
}

}  // namespace detail
}  // namespace cppde

#endif  // CPPDE_SWITCH_MODES_HPP
