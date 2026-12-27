# BLAS Thread Count

Reads or sets the thread count of the BLAS that R uses, through the
runtime entry point of the BLAS (MKL, OpenBLAS, FlexiBLAS or BLIS).

## Usage

``` r
blasThreads(n = NULL)
```

## Arguments

- n:

  Thread count to set, or `NULL` to only read it.

## Value

The thread count before the call, `NA` when the BLAS provides no getter,
invisibly when `n` is given. Attribute `api`: the BLAS whose count is
read and set, `NA` when no entry point resolved.

## Details

A batch of
[`solveBatch()`](https://dmodverse.github.io/cppDE/reference/solveBatch.md),
[`solveODEBatch()`](https://dmodverse.github.io/cppDE/reference/solveODEBatch.md)
or the `evaluateBatch` entry of a
[`cppFUN()`](https://dmodverse.github.io/cppDE/reference/cppFUN.md)
object with more than one thread runs BLAS on one thread and restores
the previous count after the batch. Outside a batch BLAS runs with the
count set here or by the BLAS itself, on one thread where the BLAS loads
an OpenMP runtime other than the libgomp of the models.

## See also

[`batchAvailable()`](https://dmodverse.github.io/cppDE/reference/batchAvailable.md)

## Examples

``` r
n <- blasThreads()
n
#> [1] 4
#> attr(,"api")
#> [1] "OpenBLAS"
old <- blasThreads(1)
blasThreads()
#> [1] 1
#> attr(,"api")
#> [1] "OpenBLAS"
if (!is.na(old)) blasThreads(old)
```
