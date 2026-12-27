/*
 Step-trace support for cppDE.

 When compiled with -DCPPDE_STEP_TRACE, the multistepper and the one-step
 controller append one row per step attempt into an in-memory buffer.  The
 generated `solve_<model>()` entry point marshals this buffer into an R list
 (element `$trace` of the result), and `solveODE()` either attaches it as a
 data.frame or writes it to a user-supplied CSV path. The shared object itself
 writes no file.

 Schema (kept in sync with the CVODE backend's trace in codegen_cvode.py):

   nst          int     accepted steps so far (pre-this-attempt)
   t            double  time at the end of the attempted step
   h            double  signed step size
   q            int     current method order
   dsm          double  acnrm * tq[2] (error-test value; < 1 => accept)
   acnrm        double  WRMS over all error-control components (state +
                        AD-derivative slots when sens is active)
   acnrm_state  double  WRMS restricted to state slots: directly comparable
                        to CVODE's state-only acnrm
   tq2          double  current-order error constant
   gamma        double  h * rl1 (Newton iteration matrix scaling)
   gamrat       double  gamma / gammap
   newton_conv  int     1 if Newton converged this attempt
   mode         string  "BDF", "NDF", "ADAMS", "ONESTEP"
   nfe,njev     int     cumulative counters (function / Jacobian evals)
   nsetups      int     cumulative LU setups
   setup_reason string  trigger for the most recent setup

 Copyright (C) 2026 Simon Beyer
 */

#ifndef CPPDE_STEP_TRACE_HPP
#define CPPDE_STEP_TRACE_HPP

#include <string>
#include <vector>

namespace cppde {
namespace ndf_detail {

struct TraceBuffer {
  std::vector<int>         nst;
  std::vector<double>      t;
  std::vector<double>      h;
  std::vector<int>         q;
  std::vector<double>      dsm;
  std::vector<double>      acnrm;
  std::vector<double>      acnrm_state;
  std::vector<double>      tq2;
  std::vector<double>      gamma;
  std::vector<double>      gamrat;
  std::vector<int>         newton_conv;
  std::vector<std::string> mode;
  std::vector<int>         nfe;
  std::vector<int>         njev;
  std::vector<int>         nsetups;
  std::vector<std::string> setup_reason;

  std::size_t size() const { return nst.size(); }

  void clear() {
    nst.clear();          t.clear();            h.clear();
    q.clear();            dsm.clear();          acnrm.clear();
    acnrm_state.clear();  tq2.clear();          gamma.clear();
    gamrat.clear();       newton_conv.clear();  mode.clear();
    nfe.clear();          njev.clear();         nsetups.clear();
    setup_reason.clear();
  }
};

// Buffer to which the steppers append rows, per thread and per solve: a plain
// static would interleave rows of concurrent solves. Null means no tracing. A
// pointer, not a thread_local TraceBuffer: see cppde_tls.hpp.
inline TraceBuffer*& trace_sink() {
  thread_local TraceBuffer* p = nullptr;
  return p;
}

struct trace_scope {
  TraceBuffer* prev;
  explicit trace_scope(TraceBuffer& buf) : prev(trace_sink()) { trace_sink() = &buf; }
  ~trace_scope() { trace_sink() = prev; }
  trace_scope(const trace_scope&) = delete;
  trace_scope& operator=(const trace_scope&) = delete;
};

} // namespace ndf_detail
} // namespace cppde

#endif // CPPDE_STEP_TRACE_HPP
