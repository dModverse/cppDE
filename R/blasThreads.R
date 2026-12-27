#' BLAS Thread Count
#'
#' @description
#' Reads or sets the thread count of the BLAS that R uses, through the runtime
#' entry point of the BLAS (MKL, OpenBLAS, FlexiBLAS or BLIS).
#'
#' @details
#' A batch of [solveBatch()], [solveODEBatch()] or the `evaluateBatch` entry of
#' a [cppFUN()] object with more than one thread runs BLAS on one thread and
#' restores the previous count after the batch. Outside a batch BLAS runs with
#' the count set here or by the BLAS itself, on one thread where the BLAS loads
#' an OpenMP runtime other than the libgomp of the models.
#'
#' @param n Thread count to set, or `NULL` to only read it.
#' @return The thread count before the call, `NA` when the BLAS provides no
#'   getter, invisibly when `n` is given. Attribute `api`: the BLAS whose count
#'   is read and set, `NA` when no entry point resolved.
#' @seealso [batchAvailable()]
#' @example inst/examples/blasThreads.R
#' @export
blasThreads <- function(n = NULL) {
  if (!is.null(n)) {
    n <- as.integer(n)
    if (length(n) != 1L || is.na(n) || n < 1L)
      stop("blasThreads: 'n' must be a single positive integer.", call. = FALSE)
    return(invisible(.Call(C_cppde_blas_threads, n)))
  }
  .Call(C_cppde_blas_threads, NULL)
}
