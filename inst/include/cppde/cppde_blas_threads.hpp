/*
 BLAS thread count around the parallel layers of cppDE.

 A parallel layer of cppDE (the OpenMP team of a batch) runs BLAS on one
 thread and restores the caller's count after the join; everywhere else BLAS
 runs with the count the caller set. The count is process-global, so it is set
 only in the serial phase, never from inside a parallel region.

 Environment variables have no effect on a loaded runtime, which reads
 OMP_NUM_THREADS when it loads. The thread count is therefore set through the
 runtime entry points probed below.

 Copyright (C) 2026 Simon Beyer
 */

#ifndef CPPDE_BLAS_THREADS_HPP
#define CPPDE_BLAS_THREADS_HPP

#ifdef _WIN32
#include <windows.h>
// windows.h defines TRUE and FALSE as int macros, which shadow R's Rboolean
// constants for every translation unit that includes this header.
#undef TRUE
#undef FALSE
#else
#include <dlfcn.h>
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

namespace cppde {
namespace detail {

// The maximum number of vendors resolved at once.  Under a dispatcher every
// entry is an alias onto one counter, which causes redundant writes only.
#define CPPDE_BLAS_MAX_VENDORS 4

// One BLAS implementation's runtime thread-count entry points.
struct blas_vendor {
  const char* name = nullptr;
  void (*set)(int) = nullptr;
  int  (*get)()    = nullptr;
};

inline void* find_symbol(const char* symbol) {
#ifdef _WIN32
  // The BLAS resides in a DLL, so the export table of the process image never
  // lists these.  The modules are searched first, the image as a fallback.
  static const char* modules[] = {"mkl_rt.dll", "mkl_rt.2.dll", "flexiblas.dll",
                                  "libopenblas.dll", "Rblas.dll", "libblas.dll",
                                  nullptr};
  for (int i = 0; modules[i] != nullptr; ++i) {
    HMODULE h = GetModuleHandleA(modules[i]);
    if (h == nullptr) continue;
    FARPROC p = GetProcAddress(h, symbol);
    if (p != nullptr) return reinterpret_cast<void*>(p);
  }
  return reinterpret_cast<void*>(GetProcAddress(GetModuleHandleA(nullptr), symbol));
#else
  return dlsym(RTLD_DEFAULT, symbol);
#endif
}

// Resolved once per process.  Runtime APIs only; the file header states why
// environment variables have no effect.
struct blas_thread_api {
  blas_vendor vendor[CPPDE_BLAS_MAX_VENDORS];
  int n = 0;

  void add(const char* nm, const char* set_sym, const char* get_sym) {
    if (n >= CPPDE_BLAS_MAX_VENDORS) return;
    void* s = find_symbol(set_sym);
    if (s == nullptr) return;
    vendor[n].name = nm;
    vendor[n].set  = reinterpret_cast<void (*)(int)>(s);
    vendor[n].get  = reinterpret_cast<int (*)()>(find_symbol(get_sym));
    ++n;
  }

  blas_thread_api() {
    // FlexiBLAS first.  It dispatches to the loaded backend and exports the names
    // of the other vendors as aliases onto the FlexiBLAS counter, so where present
    // it is the name to report.
    add("FlexiBLAS", "flexiblas_set_num_threads",  "flexiblas_get_num_threads");
    add("MKL",       "MKL_Set_Num_Threads",        "MKL_Get_Max_Threads");
    add("OpenBLAS",  "openblas_set_num_threads",   "openblas_get_num_threads");
    add("BLIS",      "bli_thread_set_num_threads", "bli_thread_get_num_threads");
  }
};

inline blas_thread_api& blas_api() {
  static blas_thread_api api;
  return api;
}

// The BLAS whose thread count cppDE controls, or nullptr if nothing resolved.
inline const char* blas_name() {
  const blas_thread_api& api = blas_api();
  return (api.n > 0) ? api.vendor[0].name : nullptr;
}

// Current thread count, or -1 when no getter resolved.
inline int blas_threads() {
  const blas_thread_api& api = blas_api();
  for (int i = 0; i < api.n; ++i)
    if (api.vendor[i].get != nullptr) return api.vendor[i].get();
  return -1;
}

// Set the count of every resolved BLAS; false when none resolved. Serial phase only.
inline bool set_blas_threads(int n) {
  blas_thread_api& api = blas_api();
  for (int i = 0; i < api.n; ++i) api.vendor[i].set(n);
  return api.n > 0;
}

// An OpenMP runtime other than libgomp in the process, as MKL with the default
// Intel threading layer loads one. A threaded BLAS would then run a second
// runtime next to the libgomp of the models.
inline bool foreign_openmp_runtime() {
  static const bool found = find_symbol("__kmpc_fork_call") != nullptr;
  return found;
}

// RAII: with `pin`, BLAS runs on one thread for the lifetime of the scope, and
// the caller's count is restored after it. Inert inside a parallel region, where
// the scope of the enclosing layer applies, and for a BLAS without a getter.
class serial_blas_scope {
public:
  explicit serial_blas_scope(bool pin) {
    if (!pin) return;
#ifdef _OPENMP
    if (omp_in_parallel()) return;
#endif
    blas_thread_api& api = blas_api();
    for (int i = 0; i < api.n; ++i) {
      if (api.vendor[i].get == nullptr) continue;
      m_saved[i] = api.vendor[i].get();
      if (m_saved[i] > 1) api.vendor[i].set(1);
    }
  }

  ~serial_blas_scope() {
    blas_thread_api& api = blas_api();
    for (int i = 0; i < api.n; ++i)
      if (m_saved[i] > 1) api.vendor[i].set(m_saved[i]);
  }

  serial_blas_scope(const serial_blas_scope&)            = delete;
  serial_blas_scope& operator=(const serial_blas_scope&) = delete;

private:
  int m_saved[CPPDE_BLAS_MAX_VENDORS] = {-1, -1, -1, -1};
};

}  // namespace detail
}  // namespace cppde

#endif  // CPPDE_BLAS_THREADS_HPP
