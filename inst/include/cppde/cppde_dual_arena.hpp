/*
 Thread-local bump arena for cppde::dual / cppde::dual2nd derivative storage.

 Design:
 - One thread-local arena per thread, growing slabs (initial 64 KiB, doubling).
 - LIFO scope-based reset via cppde::dual_arena::scope (RAII). The outermost
   scope of an arena that was empty before it returns the arena to a pool
   shared by all threads, so a terminating thread leaves no allocation behind.
   An arena is returned with at most retain_bytes of slabs and of each
   scratch buffer.
 - Bump-pointer alloc<T>(n): O(1) per allocation, no per-temporary heap call.
 - For trivially-destructible T (double, float, int, …) the alloc is a pure
   bump; no ctor/dtor bookkeeping. For non-trivially-destructible T (e.g.
   boost::multiprecision::cpp_dec_float, mpfr::mpreal) the alloc records a
   destructor entry; on scope rollback the recorded dtors are invoked LIFO.

 Usage (codegen wraps each RHS evaluation):

   void rhs(...) {
     cppde::dual_arena::scope guard;
     // ... allocate dual<double> objects via .diff(idx, n_sens) ...
   }                       // <- guard destructor pops every alloc since ctor

 Copyright (C) 2026 Simon Beyer
 */

#ifndef CPPDE_DUAL_ARENA_HPP
#define CPPDE_DUAL_ARENA_HPP

#include <array>
#include <cstddef>
#include <limits>
#include <cstdint>
#include <cstdlib>
#include <mutex>
#include <new>
#include <type_traits>
#include <vector>

namespace cppde {

class dual_arena {
public:
  static constexpr std::size_t initial_slab_bytes = 64u * 1024u;
  static constexpr std::size_t retain_bytes = 128u * 1024u * 1024u;

  struct slab {
    char*       data = nullptr;
    std::size_t cap  = 0;
    std::size_t top  = 0;
    slab() = default;
    explicit slab(std::size_t bytes)
      : data(static_cast<char*>(std::malloc(bytes))), cap(bytes), top(0)
    {
      if (data == nullptr) throw std::bad_alloc();
    }
    slab(const slab&) = delete;
    slab& operator=(const slab&) = delete;
    slab(slab&& o) noexcept : data(o.data), cap(o.cap), top(o.top) { o.data=nullptr; o.cap=0; o.top=0; }
    slab& operator=(slab&& o) noexcept {
      if (this != &o) { std::free(data); data=o.data; cap=o.cap; top=o.top; o.data=nullptr; o.cap=0; o.top=0; }
      return *this;
    }
    ~slab() { std::free(data); }
  };

  using dtor_fn = void(*)(void*);
  struct dtor_entry { dtor_fn fn; void* obj; };

  std::vector<slab>       slabs_;
  std::size_t             active_ = 0;          // index of current slab
  std::vector<dtor_entry> dtors_;
  std::size_t             depth_ = 0;           // open scopes
#ifdef CPPDE_DEBUG_ARENA
  // Debug aid: one malloc per allocation, freed by the scope that made it, so
  // that valgrind reports a tangent used after the scope ends or beyond the tangent length.
  std::vector<void*>      blocks_;
#endif
  // per-call-site scratch of cppde_tls.hpp, freed with the arena
  std::array<std::vector<double>, 4> scratch_;

  dual_arena() {
    slabs_.emplace_back(initial_slab_bytes);
  }

  // Bump allocation for trivially-destructible T (fast path).
  // Caller is responsible for writing into the returned memory.
  template<class T>
  T* alloc_trivial(std::size_t n) {
    static_assert(std::is_trivially_destructible_v<T>,
                  "alloc_trivial requires trivially-destructible T");
    T* p = static_cast<T*>(bump(alignof(T), n * sizeof(T)));
#ifdef CPPDE_POISON_ARENA
    // Debug aid: a tangent read before the first write is NaN instead of the value
    // the previous solve left at that address.
    if constexpr (std::is_floating_point_v<T>)
      for (std::size_t i = 0; i < n; ++i)
        p[i] = std::numeric_limits<T>::quiet_NaN();
#endif
    return p;
  }

  // General alloc: default-constructs n elements of T and (if non-trivial)
  // records destructors for LIFO rollback.
  template<class T>
  T* alloc(std::size_t n) {
    void* raw = bump(alignof(T), n * sizeof(T));
    T* arr = static_cast<T*>(raw);
    if constexpr (std::is_trivially_destructible_v<T>) {
      // Trivial: skip default ctor (caller writes); skip dtor tracking.
      return arr;
    } else {
      for (std::size_t i = 0; i < n; ++i) {
        ::new (static_cast<void*>(arr + i)) T();
        dtors_.push_back({ &dtor_thunk<T>, static_cast<void*>(arr + i) });
      }
      return arr;
    }
  }

  // RAII scope: snapshot active slab + top + dtor count on construction;
  // restore on destruction (calls recorded dtors in reverse).
  class scope {
    dual_arena& a_;
    std::size_t saved_active_;
    std::size_t saved_top_;
    std::size_t saved_dtors_;
    bool        release_;   // the outermost scope of an arena that was empty before it
#ifdef CPPDE_DEBUG_ARENA
    std::size_t saved_blocks_ = a_.blocks_.size();
#endif
  public:
    scope()
      : a_(arena()),
        saved_active_(a_.active_),
        saved_top_(a_.slabs_[a_.active_].top),
        saved_dtors_(a_.dtors_.size()),
        release_(a_.depth_++ == 0 && a_.clean())
    {}
    scope(const scope&)            = delete;
    scope& operator=(const scope&) = delete;
    ~scope() noexcept {
      // Pop recorded dtors LIFO.
      while (a_.dtors_.size() > saved_dtors_) {
        auto& e = a_.dtors_.back();
        e.fn(e.obj);
        a_.dtors_.pop_back();
      }
      // Slabs beyond saved_active_ are free again and the saved one rolls back
      // to saved_top_; the slabs stay allocated for reuse.
      for (std::size_t i = a_.active_; i > saved_active_; --i) {
        a_.slabs_[i].top = 0;
      }
      a_.active_ = saved_active_;
      a_.slabs_[saved_active_].top = saved_top_;
#ifdef CPPDE_DEBUG_ARENA
      while (a_.blocks_.size() > saved_blocks_) {
        std::free(a_.blocks_.back());
        a_.blocks_.pop_back();
      }
#endif
      --a_.depth_;
      if (release_) {
        a_.trim();
        pool_t& q = pool();
        std::lock_guard<std::mutex> lock(q.m);
        q.free.push_back(&a_);
        tls() = nullptr;
      }
    }
  };

  // The width a dual arms itself with when no width is set on it. Without one,
  // arm() allocates nothing and every tangent read returns the out-of-bounds
  // zero, which is invalid in a backward sweep, where the buffers are zero-armed
  // before they are written. A scope rather than a global: the forward mode opens
  // none, so a temporary without tangents stays unarmed.
  static unsigned& default_tangent_width() noexcept {
    thread_local unsigned w = 0u;
    return w;
  }

  class width_scope {
    unsigned saved_;
  public:
    explicit width_scope(unsigned n) noexcept
      : saved_(default_tangent_width()) { default_tangent_width() = n; }
    width_scope(const width_scope&)            = delete;
    width_scope& operator=(const width_scope&) = delete;
    ~width_scope() noexcept { default_tangent_width() = saved_; }
  };

  // Pointer, not `thread_local dual_arena`: a non-trivial TLS destructor
  // pins this .so against dyn.unload(). The outermost scope returns the arena to
  // the pool.
  static dual_arena*& tls() noexcept {
    thread_local dual_arena* p = nullptr;
    return p;
  }
  // A failed allocation throws std::bad_alloc, which the solve entries turn into an R error.
  static dual_arena& arena() {
    dual_arena*& p = tls();
    if (p != nullptr) return *p;
    pool_t& q = pool();
    std::lock_guard<std::mutex> lock(q.m);
    if (q.free.empty()) {
      // capacity for every arena created, so that returning one to the pool never allocates
      q.free.reserve(++q.made);
      p = new dual_arena();
    } else {
      p = q.free.back();
      q.free.pop_back();
    }
    return *p;
  }

  // The arenas not in use by a thread; at most as many as threads ran solves at once.
  struct pool_t {
    std::mutex m;
    std::vector<dual_arena*> free;
    std::size_t made = 0;
    ~pool_t() { for (dual_arena* a : free) delete a; }
  };
  static pool_t& pool() noexcept {
    static pool_t q;
    return q;
  }

  // Nothing allocated: the state after the outermost scope of a solve.
  bool clean() const noexcept {
#ifdef CPPDE_DEBUG_ARENA
    if (!blocks_.empty()) return false;
#endif
    return active_ == 0 && slabs_[0].top == 0 && dtors_.empty();
  }

  // Keeps the leading slabs up to retain_bytes, the first always, and frees the
  // other slabs and every scratch buffer above retain_bytes. Only on a clean
  // arena, where no slab is in use.
  void trim() noexcept {
    std::size_t kept = slabs_[0].cap, k = 1;
    while (k < slabs_.size() && kept + slabs_[k].cap <= retain_bytes) kept += slabs_[k++].cap;
    if (k < slabs_.size()) slabs_.erase(slabs_.begin() + static_cast<std::ptrdiff_t>(k), slabs_.end());
    for (std::vector<double>& v : scratch_)
      if (v.capacity() * sizeof(double) > retain_bytes) std::vector<double>().swap(v);
  }

  template <int Slot>
  std::vector<double>& scratch() noexcept {
    static_assert(Slot >= 0 && Slot < 4, "four scratch slots");
    return scratch_[Slot];
  }

private:
  void* bump(std::size_t align, std::size_t bytes) {
#ifdef CPPDE_DEBUG_ARENA
    (void)align;
    blocks_.push_back(std::malloc(bytes > 0 ? bytes : 1));
    return blocks_.back();
#endif
    slab* s = &slabs_[active_];
    std::size_t aligned = (s->top + (align - 1)) & ~(align - 1);
    if (aligned + bytes > s->cap) {
      grow(align, bytes);
      s = &slabs_[active_];
      aligned = (s->top + (align - 1)) & ~(align - 1);
    }
    void* p = s->data + aligned;
    s->top = aligned + bytes;
    return p;
  }

  void grow(std::size_t align, std::size_t bytes) {
    // Find an existing free slab past active_ that fits, or push a new one.
    std::size_t need = bytes + align;  // worst-case alignment slack
    for (std::size_t i = active_ + 1; i < slabs_.size(); ++i) {
      if (slabs_[i].cap >= need) {
        active_ = i;
        slabs_[i].top = 0;
        return;
      }
    }
    std::size_t prev_cap = slabs_.back().cap;
    std::size_t new_cap = prev_cap * 2;
    if (new_cap < need) new_cap = need;
    slabs_.emplace_back(new_cap);
    active_ = slabs_.size() - 1;
  }

  template<class T>
  static void dtor_thunk(void* p) noexcept(std::is_nothrow_destructible_v<T>) {
    static_cast<T*>(p)->~T();
  }
};

} // namespace cppde

#endif // CPPDE_DUAL_ARENA_HPP
