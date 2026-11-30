# BLAS runs with the caller's thread count outside a batch and on one thread inside a batch of
# more than one thread, the caller's count restored after it.

skip_on_cran()

test_that("a batch and a single solve leave the BLAS count where it was", {
  skip_if(is.na(blasThreads()), "no BLAS thread-count getter resolved")
  old <- blasThreads(2)
  on.exit(blasThreads(old), add = TRUE)
  m <- cppODE(c(A = "-k*A", B = "k*A"), modelname = "blasthreads", deriv = FALSE,
              outdir = tempdir(), verbose = FALSE)
  cs <- lapply(c(0.5, 1, 2), function(k) list(parms = c(A = 1, B = 0, k = k)))
  invisible(solveODEBatch(m, cs, times = c(0, 1), cores = 2))
  expect_identical(as.integer(blasThreads()), 2L)
  invisible(solveODE(m, times = c(0, 1), parms = c(A = 1, B = 0, k = 1)))
  expect_identical(as.integer(blasThreads()), 2L)
})
