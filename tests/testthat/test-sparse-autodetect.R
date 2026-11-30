# An explicit method stays dense, and a sparse Jacobian gives the first-order
# sensitivities a dense one gives.

skip_on_cran()

# Without KLU the R layer forces every model to dense before codegen sees it.
skip_if_not(isTRUE(cppDE:::cvodeConfig$klu_available),
            "KLU not available; auto-detection is forced to dense")

lu_of <- function(mod) if (isTRUE(attr(mod, "sparse"))) "sparse" else "dense"

# Bidiagonal chain: dx_i = k*x_{i-1} - k*x_i.
chain_rhs <- function(n) {
  eqs <- vapply(seq_len(n), function(i)
    if (i == 1L) "-k*x1" else sprintf("k*x%d - k*x%d", i - 1L, i), "")
  stats::setNames(eqs, paste0("x", seq_len(n)))
}

test_that("an explicit method stays dense however sparse the system looks", {
  # tsit5 skips Jacobian generation, so the nnz count is 0. Read naively that
  # is a perfectly sparse matrix and, above 8 states, would select KLU for a
  # system that has no iteration matrix at all.
  mod <- cppODE(chain_rhs(40), deriv = FALSE, method = "tsit5", compile = FALSE,
                verbose = FALSE, outdir = tempdir(), modelname = "autodet_tsit5")
  expect_identical(lu_of(mod), "dense")
})

# --------------------------------------------------------------------------
# Sparse + first-order sensitivities

# Chain of 8 states with a bidiagonal Jacobian.
sens_n   <- 8L
sens_nms <- paste0("x", seq_len(sens_n))
sens_rhs <- setNames(c("-k1*x1",
                       paste0("k", seq_len(sens_n - 1L), "*x",
                              seq_len(sens_n - 1L), " - k", seq(2L, sens_n),
                              "*x", seq(2L, sens_n))[seq_len(sens_n - 1L)]),
                     sens_nms)
sens_rhs[[sens_n]] <- paste0("k", sens_n - 1L, "*x", sens_n - 1L)

# Models of the solve tests below, built once and linked into one shared object.
solve_mod <- list(
  sparse = cppODE(sens_rhs, modelname = "sens_sparse", deriv = TRUE,
                  sparse = TRUE, compile = FALSE, outdir = tempdir(),
                  verbose = FALSE),
  dense = cppODE(sens_rhs, modelname = "sens_dense", deriv = TRUE,
                 sparse = FALSE, compile = FALSE, outdir = tempdir(),
                 verbose = FALSE)
)
do.call(compile, c(unname(solve_mod),
                   list(output = "test_sparse_autodetect", cores = test_cores())))

test_that("sparse Jacobian and dense Jacobian agree on first-order sensitivities", {
  parms <- c(setNames(c(10, rep(0, sens_n - 1L)), sens_nms),
             setNames(seq(0.7, by = 0.3, length.out = sens_n - 1L),
                      paste0("k", seq_len(sens_n - 1L))))
  tt <- c(0, 0.5, 1, 2, 4, 8)

  sp <- solve_mod$sparse
  # Sparse first, before anything has run a dense LU in this session.
  out_sp <- solveODE(sp, tt, parms)

  dn <- solve_mod$dense
  out_dn <- solveODE(dn, tt, parms)

  expect_identical(out_sp$diagnostics$return_code, 0L)
  expect_equal(out_sp$variable, out_dn$variable, tolerance = 1e-6)
  expect_equal(out_sp$tangent, out_dn$tangent, tolerance = 1e-6)
})
