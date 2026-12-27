# Clear the Cached Entry Points of Shared Objects

[`cppFUN()`](https://dmodverse.github.io/cppDE/reference/cppFUN.md)
objects and
[`solveODE()`](https://dmodverse.github.io/cppDE/reference/solveODE.md)
cache the shared object that exports each generated entry point.
Recompiling a model into a shared object of another name invalidates the
cached entry; this function clears the cache.
[`compile()`](https://dmodverse.github.io/cppDE/reference/compile.md)
calls it automatically. It is not required after loading or unloading a
shared object.

## Usage

``` r
clearNativeSymbols()
```

## Value

`NULL`, invisibly.

## Examples

``` r
## After a model was recompiled into a shared object of another name
clearNativeSymbols()
```
