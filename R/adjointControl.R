#' Controls of a Reverse Solve
#'
#' @description
#' Options for the backward sweep of a model compiled with
#' `derivMode = "reverse"`: verification of the sweep against the tolerances and
#' output of the grid used. Passed to [solveODE()], [solveODEBatch()],
#' [prepareBatch()] and [solveBatch()] as `adjoint`.
#'
#' @param refine Logical, default `FALSE`. Check each step of the sweep against
#'   `reltol` and `abstol`, and with `gradtol` the contribution of the step to the
#'   gradient as well; a step that fails the test is repeated in substeps. The solve
#'   then also returns `$correction`, see [solveODE()].
#' @param gradtol Positive number, the absolute tolerance on the gradient.
#'   Default `NULL`: no test on the gradient. On a [cppODE()] model used only
#'   with `refine = TRUE`; on a [cvode()] model the absolute tolerance of the
#'   gradient quadrature in the backward problem's error test.
#' @param trace Logical, default `FALSE`. Return `$adjoint`.
#'
#' @details `refine` and `trace` are an error on a [cvode()] model.
#'
#' @return A list of class `cppDEadjointControl`.
#'
#' A solve with `trace` returns `$adjoint`, of class `cppDEadjoint`: `time`
#' and `h`, the start and length of each step of the sweep; `lambda`,
#' `[n_steps, n_states, n_seed]`, the adjoint state at each step's start;
#' `eta`, `[n_steps, n_seed]`, lambda times each step's local error estimate,
#' `NA` for `bdf` and `adams` under `refine`. Under `refine` also `substeps`,
#' the number of substeps per step, and `failures`, the number of steps over all
#' seed columns that failed the test at the largest substep count.
#'
#' @seealso [solveODE()];
#'   [Reverse mode: the discrete adjoint](https://dmodverse.github.io/cppDE/articles/methods-reverse.html) and
#'   [Grid and refinement of the sweep](https://dmodverse.github.io/cppDE/articles/methods-reverse-checks.html) on the
#'   cppDE site.
#' @example inst/examples/adjointControl.R
#' @export
adjointControl <- function(refine = FALSE, gradtol = NULL, trace = FALSE) {
  if (!is.logical(refine) || length(refine) != 1L || is.na(refine))
    stop("'refine' must be TRUE or FALSE", call. = FALSE)
  if (!is.logical(trace) || length(trace) != 1L || is.na(trace))
    stop("'trace' must be TRUE or FALSE", call. = FALSE)
  if (!is.null(gradtol) &&
      (!is.numeric(gradtol) || length(gradtol) != 1L || !isTRUE(gradtol > 0)))
    stop("'gradtol' must be a positive number", call. = FALSE)
  structure(list(refine = refine, gradtol = gradtol, trace = trace),
            class = "cppDEadjointControl")
}

# Whether the solve returns $adjoint.
.adjointWanted <- function(ctl)
  !is.null(ctl) && ctl$trace

# The entries of the solve argument list that hold the control. A solve
# without a cotangent sweeps nothing and takes none.
.adjointArgs <- function(ctl, model, has_cotangent, is_cvode) {
  if (is.null(ctl)) return(list())
  if (!inherits(ctl, "cppDEadjointControl"))
    stop("'adjoint' must come from adjointControl()", call. = FALSE)
  mode <- attr(model, "derivMode")
  if (!identical(mode, "reverse"))
    stop("'adjoint' controls the backward pass of a model compiled with ",
         "derivMode = \"reverse\"", call. = FALSE)
  if (is_cvode) {
    if (ctl$trace || ctl$refine)
      stop("on the CVODE backend 'adjoint' takes 'gradtol' alone: the backward ",
           "problem is CVODES' own continuous adjoint, with no discrete steps ",
           "to check or report", call. = FALSE)
    if (!has_cotangent || is.null(ctl$gradtol)) return(list())
    return(list(gradtol = as.double(ctl$gradtol)))
  }
  if (!has_cotangent) return(list())
  out <- list()
  if (.adjointWanted(ctl)) out$adjoint_grid <- TRUE
  if (ctl$refine) {
    out$refine <- 1
    if (!is.null(ctl$gradtol)) out$gradtol <- as.double(ctl$gradtol)
  }
  out
}

# The sweep's grid as $adjoint.
.adjointResult <- function(result, prep) {
  g <- result$adjointGrid
  result$adjointGrid <- NULL
  if (is.null(g) || !isTRUE(prep$adjoint_wanted)) return(result)
  if (is.null(dimnames(g$lambda)))
    dimnames(g$lambda) <- list(step = NULL, variable = prep$variables,
                               seed = prep$seed_names)
  if (is.null(dimnames(g$eta))) dimnames(g$eta) <- list(NULL, prep$seed_names)
  result$adjoint <- structure(g, class = "cppDEadjoint")
  result
}

#' @export
print.cppDEadjoint <- function(x, ...) {
  cat("<cppDEadjoint>", length(x$time), "steps,",
      dim(x$lambda)[2L], "states,", dim(x$lambda)[3L], "seed(s)\n")
  invisible(x)
}
