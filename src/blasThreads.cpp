/*
 R entry of the BLAS thread count, and the registration of the native routines.

 Copyright (C) 2026 Simon Beyer
 */

#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

#include <cppde/cppde_blas_threads.hpp>

// The BLAS thread count before the call, NA without a getter; with `n` an
// integer, every resolved BLAS is set to it. Attribute "api": the BLAS controlled,
// NA when no entry point resolved.
extern "C" SEXP cppde_blas_threads(SEXP n) {
  const int before = cppde::detail::blas_threads();
  if (!Rf_isNull(n)) cppde::detail::set_blas_threads(Rf_asInteger(n));
  SEXP out = PROTECT(Rf_ScalarInteger(before > 0 ? before : NA_INTEGER));
  const char* nm = cppde::detail::blas_name();
  SEXP api = PROTECT(Rf_ScalarString(nm != nullptr ? Rf_mkChar(nm) : NA_STRING));
  Rf_setAttrib(out, Rf_install("api"), api);
  UNPROTECT(2);
  return out;
}

extern "C" SEXP cppde_ptc(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" int cppde_ptc_v1(void (*)(double*, double*, double*, double*, double*, double*, int*, int*,
                                     int*, int*, int*),
                            int, int, int, double*, const double*, int, const int*, const int*, int,
                            const double*, const double*, const double*, int, int*, char*, int);
extern "C" SEXP cppde_ptc_entry(void);
extern "C" SEXP cppde_forcing_values(SEXP, SEXP, SEXP);
extern "C" SEXP cppde_eval_prep(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP cppde_eval_wrap(SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP cppde_eval_many(SEXP, SEXP, SEXP, SEXP);
extern "C" SEXP cppde_release_store(SEXP);

static const R_CallMethodDef callMethods[] = {
  {"cppde_blas_threads", (DL_FUNC) &cppde_blas_threads, 1},
  {"cppde_ptc",       (DL_FUNC) &cppde_ptc,       9},
  {"cppde_ptc_entry", (DL_FUNC) &cppde_ptc_entry, 0},
  {"cppde_forcing_values", (DL_FUNC) &cppde_forcing_values, 3},
  {"cppde_eval_prep",      (DL_FUNC) &cppde_eval_prep,      6},
  {"cppde_eval_wrap",      (DL_FUNC) &cppde_eval_wrap,      4},
  {"cppde_eval_many",      (DL_FUNC) &cppde_eval_many,      4},
  {"cppde_release_store",  (DL_FUNC) &cppde_release_store,  1},
  {NULL, NULL, 0}
};

extern "C" void R_init_cppDE(DllInfo* dll) {
  R_registerRoutines(dll, NULL, callMethods, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
  R_RegisterCCallable("cppDE", "cppde_ptc_v1", (DL_FUNC) &cppde_ptc_v1);
}
