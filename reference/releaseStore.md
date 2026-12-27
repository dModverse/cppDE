# Release the Checkpoints of a Reverse Solve

Immediately frees the checkpoints retained by a solve with
`keepStore = TRUE`. Otherwise they are freed at the next garbage
collection, which does not account for their memory. A solve with a
released store integrates again.

## Usage

``` r
releaseStore(store)
```

## Arguments

- store:

  The `$store` of a solve, or a list of them; `NULL` entries are
  skipped.

## Value

Invisibly, the number of stores freed.

## See also

[`solveODE()`](https://dmodverse.github.io/cppDE/reference/solveODE.md)

## Examples

``` r
# \donttest{
if (codegenAvailable()) {
  rev <- cppODE(c(A = "-k1*A", B = "k1*A - k2*B"), derivMode = "reverse",
                modelname = "releaseStore_example")
  parms <- c(A = 1, B = 0, k1 = 0.5, k2 = 0.2)
  first <- solveODE(rev, 0:10, parms, keepStore = TRUE)
  onB <- cbind(A = 0, B = rep(1, 11))
  solveODE(rev, 0:10, parms, cotangent = onB, store = first$store)$cotangent
  ## releaseStore() frees the checkpoints; a solve given the store integrates again
  releaseStore(first$store)
  solveODE(rev, 0:10, parms, cotangent = onB, store = first$store)$cotangent
}
#> using C++ compiler: g++ [-O2 -DNDEBUG -w -fPIC -fopenmp]
#>          [,1]
#> A    3.957110
#> B    4.905394
#> k1   1.036050
#> k2 -12.529726
# }
```
