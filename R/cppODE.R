#' Generate and Compile a C++ ODE Solver
#'
#' Generates C++ source code for an ODE system \eqn{\dot{x} = f(x, p)},
#' compiles it via `R CMD SHLIB`, and returns a handle for use with
#' [solveODE()]. The four available methods (`"bdf"`, `"adams"`,
#' `"rb4"`, `"tsit5"`) and their selection criteria, the dual-number
#' sensitivity framework, and the event handling are described in the
#' articles [Stepping and error control](https://dmodverse.github.io/cppDE/articles/methods-stepping.html),
#' [Forward sensitivities](https://dmodverse.github.io/cppDE/articles/methods-forward.html) and
#' [Events, switches and saltation](https://dmodverse.github.io/cppDE/articles/methods-events.html).
#'
#' Events are specified as a `data.frame` with columns `var` (affected
#' variable), `value` (expression to apply), `method` (`"replace"`,
#' `"add"`, or `"multiply"`), and exactly one of `time` (event time) or
#' `root` (root expression); any other column is an error. A root event fires
#' on crossings in both directions. `rootfunc` terminates integration:
#' `"equilibrate"` stops at steady state (see `roottol` in [solveODE()]); a
#' character vector of expressions stops at the first zero crossing.
#'
#' A time event fires when the event time lies between the first and the last
#' integration time, the first included and the last not; with
#' `includeTimeZero` the integration times contain 0. An event at the first
#' time is applied before the solve starts. An event inside the window adds the
#' event time to the output, with the state after the event in that row. An event
#' before the first or at or after the last time is ignored and changes neither
#' the output nor the span of the integration. With a single integration time,
#' the events at that time are applied.
#'
#' A comparison `<`, `<=`, `>`, `>=` switches the right-hand side if the
#' difference of the two sides depends on a state or the time, inside
#' `piecewise()`, a logical operator or a product, for instance
#' `"piecewise(1, time > ts && time <= t2, 0)"` or `"kin - v*(x > 0)"`. The same
#' applies to `Heaviside()` and `sign()` of an expression in a state or the time.
#' The switch occurs where the difference or the expression crosses zero. The
#' solver locates each crossing as a root, so a short pulse is not stepped over,
#' and the sensitivities include the jump. A switch adds no output row and is not
#' limited by `maxroot`. Each branch is evaluated a step beyond the switch and
#' must be defined there. Where both branches drive the solution onto the
#' switching surface, the solution slides along the surface.
#' [Events, switches and saltation](https://dmodverse.github.io/cppDE/articles/methods-events.html#sliding)
#' describes the numerical treatment of crossings and slides. `==` and `!=` are
#' evaluated as written.
#'
#' @param rhs Named character vector of ODE right-hand sides, see
#'   [expressions]. Names are the state variables.
#' @param events Optional event `data.frame`, see Details. Default `NULL`.
#' @param rootfunc Optional integration-termination root: `"equilibrate"`
#'   or a character vector of expressions. Default `NULL`.
#' @param fixed Optional character vector of state or parameter names
#'   excluded from sensitivities at compile time. Default `NULL`.
#' @param forcings Optional character vector, the names of the forcings in
#'   `rhs`. The data are passed as `forcings` to [solveODE()]. Default `NULL`.
#' @param compile Logical. Compile and load the generated C++ code. Default
#'   `TRUE`; with `FALSE`, compile several models together with [compile()].
#' @param modelname Optional base name for the generated source file
#'   and exported C symbols. A random identifier is used when `NULL`.
#' @param outdir Directory for the generated C++ source. Default
#'   `tempdir()`.
#' @param deriv Logical. Compute first-order parameter sensitivities. Default
#'   `TRUE`. Ignored under `derivMode = "reverse"` and `"forward-reverse"`.
#' @param deriv2 Logical. Compute second-order parameter sensitivities;
#'   implies `deriv = TRUE`. Default `FALSE`. `derivMode = "forward-forward"`
#'   is the preferred notation.
#' @param includeTimeZero Logical. Ensure that `0` is part of the
#'   integration times. Default `TRUE`.
#' @param useDenseOutput Logical. Use the dense output of the method for
#'   user-requested time points. Default `TRUE`. Applies to `method = "rb4"`
#'   and `"tsit5"`, whose interpolant is of lower order than the method;
#'   with `FALSE` the solver steps exactly to each requested time. `FALSE` is
#'   ignored with a warning for `"bdf"` and `"adams"` and under the reverse
#'   modes.
#' @param sparse Logical or `NULL`. `NULL` (default) selects sparse or
#'   dense LU from the Jacobian sparsity; `TRUE` forces sparse, `FALSE`
#'   forces dense. Sparse LU requires KLU at install time, see [installLibs()].
#' @param method Integration method: `"bdf"` (default), `"adams"`,
#'   `"rb4"`, or `"tsit5"`.
#' @param useNDF Logical. Use the NDF coefficients of Shampine and Reichelt
#'   in the BDF corrector. Default `TRUE`. Applies to `method = "bdf"`; ignored
#'   otherwise.
#' @param derivMode Direction of differentiation.
#'   * `"forward"` (default): forward sensitivities as built by `deriv`,
#'     returned as `$tangent`.
#'   * `"reverse"`: no forward sensitivities; the model takes a `cotangent` in
#'     [solveODE()] and returns `$cotangent`, one row per state and parameter.
#'     Under `"bdf"` the sweep solves the corrector equation of every step to
#'     `reltol` and `abstol`, under `"adams"` it transposes the corrector
#'     iterations of the value run.
#'   * `"forward-forward"`: the same as `deriv2 = TRUE`, returning `$hessian`.
#'   * `"forward-reverse"`: returns `$tangent`, `$cotangent` and `$curvature`,
#'     the derivatives of `$cotangent` along each tangent direction, with the
#'     corrector treated as under `"reverse"`.
#' @param profile Logical, default `FALSE`. Compile with timers that print a
#'   summary per category to the standard error stream after each solve.
#' @param stepTrace Logical, default `FALSE`. Compile to record per-step
#'   diagnostics, returned as `$trace` by [solveODE()].
#' @param verbose Logical. Print progress messages. Default `FALSE`.
#'
#' @return The compiled model name (character) with the attributes
#'   required by [solveODE()]: `equations`, `srcfile`, `variables`,
#'   `parameters`, `forcings`, `events`, `rootfunc`, `fixed` (the
#'   compile-time set), `deriv`, `deriv2`, `derivMode`, `sparse`, `method`
#'   (`"rosenbrock4"` for `"rb4"`), `useNDF`, `solveAbi`, `dimNames` (with
#'   element `sens` only when `deriv` is `TRUE`), `compileArgs`, and `linkArgs`
#'   when OpenMP is available.
#'
#' @example inst/examples/cppODE.R
#' @importFrom stats setNames
#' @seealso [expressions] for the syntax of equations; [solveODE()] for
#'   integration; [cvode()] for the
#'   SUNDIALS-backed alternative; [cppFUN()] for algebraic functions;
#'   [Code generation](https://dmodverse.github.io/cppDE/articles/methods-codegen.html),
#'   [Stepping and error control](https://dmodverse.github.io/cppDE/articles/methods-stepping.html),
#'   [Forward sensitivities](https://dmodverse.github.io/cppDE/articles/methods-forward.html),
#'   [Events, switches and saltation](https://dmodverse.github.io/cppDE/articles/methods-events.html),
#'   [Reverse mode: the discrete adjoint](https://dmodverse.github.io/cppDE/articles/methods-reverse.html)
#'   and [Events in reverse mode](https://dmodverse.github.io/cppDE/articles/methods-reverse-events.html)
#'   on the cppDE site.
#' @export
cppODE <- function(rhs, events = NULL, rootfunc = NULL, fixed = NULL, forcings = NULL,
                   compile = TRUE, modelname = NULL, outdir = tempdir(),
                   deriv = TRUE, deriv2 = FALSE,
                   includeTimeZero = TRUE, useDenseOutput = TRUE,
                   sparse = NULL,
                   method = c("bdf", "adams", "rb4", "tsit5"),
                   useNDF = TRUE,
                   derivMode = c("forward", "reverse",
                                 "forward-forward", "forward-reverse"),
                   profile = FALSE, stepTrace = FALSE, verbose = FALSE) {

  # --- Validate arguments ---
  derivMode <- match.arg(derivMode)
  # deriv2 = TRUE selects "forward-forward", and the object takes that name.
  if (identical(derivMode, "forward-forward")) deriv2 <- TRUE
  if (deriv2 && identical(derivMode, "forward")) derivMode <- "forward-forward"
  second_reverse <- identical(derivMode, "forward-reverse")
  is_reverse <- second_reverse || identical(derivMode, "reverse")
  if (is_reverse) {
    # First order backwards integrates in plain double: no forward tangents at
    # all. Forward over reverse integrates in a dual and sweeps in the same
    # type, so the derivatives of the gradient come out with it.
    if (deriv2 && !second_reverse)
      stop("deriv2 = TRUE with derivMode = \"reverse\" is derivMode = ",
           "\"forward-reverse\"; ask for that instead.", call. = FALSE)
    deriv  <- second_reverse
    deriv2 <- FALSE
  }
  if (deriv2 && !deriv) {
    warning("deriv2 = TRUE requires deriv = TRUE. Setting deriv = TRUE automatically.")
    deriv <- TRUE
  }
  method <- match.arg(method)
  if (method == "rb4") method <- "rosenbrock4"
  # Both multistep methods ("bdf", "adams") instantiate cppde::multistepper,
  # selected at compile time by the multistep_method enum; the single-step ones
  # use onestep_controller / onestep_dense_output.
  is_multistep <- function(m) m %in% c("bdf", "adams")
  is_explicit  <- function(m) m %in% c("tsit5")
  is_rosenbrock <- function(m) m %in% c("rosenbrock4")

  # The reverse trajectory checkpoints inside the dense loop; the controlled
  # loop steps in place and clips to the next output time, where a checkpoint
  # would need the state before the step rather than after it.
  if (is_reverse && !useDenseOutput) {
    warning("'useDenseOutput = FALSE' is ignored under derivMode = \"reverse\"; ",
            "the reverse pass checkpoints in the dense loop", call. = FALSE)
    useDenseOutput <- TRUE
  }
  if (!useDenseOutput && is_multistep(method)) {
    warning("'useDenseOutput = FALSE' is ignored for method = \"", method,
            "\"; multistep methods always use Nordsieck dense output",
            call. = FALSE)
    useDenseOutput <- TRUE
  }

  # --- Clean up ODE definitions ---
  rhs <- unclass(rhs)
  rhs <- gsub("\n", "", rhs)

  # Every expression the model is built from. Numeric event columns hold no
  # identifiers, and "equilibrate" is a keyword of rootfunc, not an expression.
  checkSymbolNames(rhs, forcings, fixed)
  checkConstantNames(names(rhs), forcings, fixed, events$var)
  if (!is.null(events)) {
    checkEventColumns(events)
    for (col in c("var", "value", "time", "root"))
      if (col %in% names(events) && is.character(events[[col]]))
        checkSymbolNames(events[[col]])
  }
  if (!is.null(rootfunc) && !identical(tolower(rootfunc), "equilibrate"))
    checkSymbolNames(rootfunc)

  # --- Extract variable and parameter names ---
  variables <- names(rhs)

  # Collect all expressions for symbol extraction
  all_expressions <- rhs
  if (!is.null(events)) {
    bad <- which(!xor(!is.na(events$time), !is.na(events$root)))
    if (length(bad) > 0) {
      stop(
        sprintf(
          "Each event must define exactly one of 'time' or 'root'. Invalid event(s): %s",
          paste(bad, collapse = ", ")
        )
      )
    }
    all_expressions <- c(all_expressions,
                         events$value,
                         if ("time" %in% names(events)) events$time,
                         if ("root" %in% names(events)) events$root)
  }
  # Include rootfunc expressions (but not "equilibrate" which is a keyword)
  if (!is.null(rootfunc) && !identical(tolower(rootfunc), "equilibrate")) {
    all_expressions <- c(all_expressions, rootfunc)
  }

  symbols <- getSymbols(all_expressions)

  # --- Validate forcings ---
  if (is.null(forcings)) forcings <- character(0)

  # Forcings must be symbols in rhs but NOT state names
  if (length(forcings) > 0) {
    unknown_forcings <- setdiff(forcings, symbols)
    if (length(unknown_forcings) > 0) {
      stop("Unknown forcing symbols: ", paste(unknown_forcings, collapse = ", "))
    }
    forcing_states <- intersect(forcings, variables)
    if (length(forcing_states) > 0) {
      stop("Forcing names cannot be state variables: ", paste(forcing_states, collapse = ", "))
    }
  }
  n_forcings <- length(forcings)

  # Parameters are symbols that are not variables, forcings, or time

  params <- setdiff(symbols, c(variables, forcings, "time"))

  # --- Handle fixed initial conditions and parameters ---
  if (is.null(fixed)) fixed <- character(0)
  fixed_initials <- if (deriv) intersect(fixed, variables) else character(0)
  fixed_params <- if (deriv) intersect(fixed, params) else character(0)
  sens_initials  <- if (deriv) setdiff(variables, fixed_initials) else character(0)
  sens_params  <- if (deriv) setdiff(params, fixed_params) else character(0)

  # Index maps
  variable_idx0 <- setNames(seq_along(variables) - 1L, variables)
  param_idx0 <- setNames(seq_along(params) - 1L, params)
  fixed_initial_idx  <- variable_idx0[fixed_initials]
  fixed_param_idx  <- param_idx0[fixed_params]

  # --- Calculate dimensions ---
  n_variables <- length(variables)
  n_params <- length(params)
  n_sens_initials <- length(sens_initials)
  n_sens_params <- length(sens_params)
  n_total_sens <- n_sens_initials + n_sens_params

  # Tangents come from the thread-local arena at the width ncol(tangent) gives,
  # read at run time.
  is_heap <- deriv || deriv2
  # Heap AD needs the runtime size on every diff() so the slab is allocated.
  dyn_arg <- if (is_heap) ", n_sens" else ""

  # --- Generate unique model name ---
  if (is.null(modelname)) {
    modelname <- randomModelname("x")
  }
  modelname <- unique_modelname(modelname)

  # Lazy import
  codegen <- get_codegen_cppODE_py()

  if (verbose) message("Generating ODE and Jacobian code...")

  # The scalar the model body is written in, spelled out, plus the derivative
  # layer count and arena flag of that scalar, so the codegen never infers them from the name.
  numType <- if (deriv2) "cppde::dual2nd<double>"
             else if (deriv) "cppde::dual<double>"
             else "double"
  numLevel <- if (deriv2) 2L else if (deriv) 1L else 0L
  numArena <- deriv || deriv2

  # Auto-selected sparse without KLU -> dense. An explicit sparse = TRUE
  # is left alone and reaches compile().
  sparse_for_codegen <- sparse
  if (is.null(sparse) && !isTRUE(cvodeConfig$klu_available)) {
    sparse_for_codegen <- FALSE
  }

  codegen_result <- codegen$generate_ode_cpp(
    rhs_dict = as.list(setNames(rhs, variables)),
    params_list = params,
    num_type = numType,
    ad_level = numLevel,
    arena = numArena,
    fixed_states = fixed_initials,
    fixed_params = fixed_params,
    forcings_list = forcings,
    sparse = sparse_for_codegen,
    # An explicit method needs no Jacobian outside the reverse modes.
    skip_jacobian = is_explicit(method) && !is_reverse,
    # The step adjoint needs two contractions of f, emitted in the model's scalar.
    emit_contractions = is_reverse,
    # The Rosenbrock adjoint and the sliding adjoint need the derivative of the
    # Jacobian times a vector.
    emit_jvp = is_reverse
  )

  ode_code <- codegen_result$ode_code
  jac_code <- codegen_result$jac_code
  adj_code <- codegen_result$adj_code
  data_code <- codegen_result$data_code %||% ""

  if (verbose) message("  \u2713 ODE and Jacobian generated")

  # Modes of the switches on a state or the time, which the solve locates as
  # roots. Their root events come with the event code.
  n_modes <- as.integer(codegen$state_switch_count(
    rhs_dict = as.list(setNames(rhs, variables)),
    params_list = params, forcings_list = forcings))
  # --- Sparse LU decision ---
  # use_sparse must match what the codegen generated: the Jacobian functor
  # signature is tied to the stepper's matrix type.
  use_sparse <- isTRUE(codegen_result$use_sparse)

  if (use_sparse) {
    stats <- codegen_result$sparsity_stats
    message(sprintf("Sparse Jacobian detected (%dx%d, %d nnz, %.3f%% sparse)",
                    stats$n, stats$n, stats$jac_nnz, stats$jac_zeros_pct))
  }

  # --- Generate event code if needed ---
  event_code <- event_adj_code <- ""
  if (!is.null(events) || n_modes > 0L) {
    if (verbose) message("Generating event code...")

    event_lines <- codegen$generate_event_code(
      events_df = events,
      states_list = variables,
      params_list = params,
      n_states = n_variables,
      num_type = numType,
      ad_level = numLevel,
      arena = numArena,
      forcings_list = forcings,
      rhs_dict = as.list(setNames(rhs, variables))
    )

    event_code <- paste(event_lines, collapse = "\n")

    ## Fixed-event times as plain-double expressions over the flat [states, params]
    ## vector, so the batch entry can size the output exactly. NULL means it cannot:
    ## a root event, or a time built from a forcing.
    if (!is.null(events))
      event_time_exprs <- codegen$fixed_event_time_exprs(
        events_df = events, states_list = variables, params_list = params,
        n_states = n_variables, forcings_list = forcings)
  }

  # The terms the event-jump adjoint needs. Emitted for every reverse model, since
  # a rootfunc can jump too.
  if (is_reverse) {
    event_adj_code <- paste(codegen$generate_event_code(
      events_df = events,
      states_list = variables,
      params_list = params,
      n_states = n_variables,
      num_type = numType,
      ad_level = numLevel,
      arena = numArena,
      forcings_list = forcings,
      rhs_dict = as.list(setNames(rhs, variables)),
      emit_adjoint = TRUE
    ), collapse = "\n")
  }

  # --- Generate rootfunc code if needed ---
  rootfunc_code <- ""
  if (!is.null(rootfunc)) {
    if (verbose) message("Generating rootfunc code...")

    rootfunc_lines <- codegen$generate_rootfunc_code(
      rootfunc = rootfunc,
      states_list = variables,
      params_list = params,
      n_states = n_variables,
      num_type = numType,
      ad_level = numLevel,
      arena = numArena,
      forcings_list = forcings
    )

    rootfunc_code <- paste(rootfunc_lines, collapse = "\n")
    if (verbose) message("  \u2713 rootfunc generated")
  }

  # --- Generate forcing initialization code ---
  forcing_init_code <- paste(codegen$generate_forcing_init_code(n_forcings, numType), collapse = "\n")


  # --- C++ includes ---
  includings <- c(
    "#define R_NO_REMAP",
    "#include <R.h>",
    "#include <Rinternals.h>",
    "#include <algorithm>",
    "#include <array>",
    "#include <memory>",
    "#include <vector>",
    "#include <cmath>",
    "#include <climits>",
    "#include <cstdio>",
    "#include <string>",
    "#include <cppde/cppde.hpp>",
    "#include <cppde/cppde_r_batch.hpp>",
    if (is_reverse) c("#include <cppde/cppde_adjoint_step.hpp>",
                      "#include <cppde/cppde_extrapolated_flow.hpp>",
                      "#include <cppde/cppde_sliding_adjoint.hpp>") else NULL
  )

  # --- Using declarations ---
  # No scalar alias: the emitted code spells cppde::dual<double> out.
  usings <- "using namespace cppde;"

  # --- Observer ---
  observer_lines <- c(
    "// Observer: stores trajectory values in vectors",
    "struct observer {",
    sprintf("  std::vector<%s>& times;", numType),
    sprintf("  std::vector<%s>& y;", numType),
    "",
    sprintf("  explicit observer(std::vector<%s>& t, std::vector<%s>& y_)", numType, numType),
    "    : times(t), y(y_) {}",
    "",
    sprintf("  void operator()(const cppde::vector_t<%s>& x, const %s& t) {", numType, numType),
    "    times.push_back(t);",
    "    for (size_t i = 0; i < x.size(); ++i) y.push_back(x[i]);",
    "  }",
    "};"
  )
  observer_code <- paste(observer_lines, collapse = "\n")

  # --- Solver function (externC) ---
  externC <- c(
    "// Pure C++ solve: no R API, no escaping exceptions. Results are copied to",
    "// plain double here, before the arena scope that holds the tangents closes.",
    "static int solve_impl(const cppde::rbatch::solve_args& args,",
    "                      cppde::rbatch::solve_result& res) noexcept {",
    "try {",
    "",
    "  cppde::dual_arena::scope _cppde_arena_scope;",
    "  cppde::ndf_detail::trace_scope _cppde_trace_scope(res.trace);",
    "  // Step-size bounds of a refined run, none unless the caller set them.",
    "  cppde::step_limit_scope _cppde_sl_scope(args.limits);",
    "",
    "  StepChecker checker(args.maxattempts, args.maxsteps);",
    "",
    sprintf("  cppde::vector_t<%s> x(%d);", numType, n_variables),
    sprintf("  cppde::vector_t<%s> full_params(%d);", numType, n_variables + n_params),
    ""
  )

  # --- Custom sensitivity initial values ---
  if (deriv) {
    externC <- c(
      externC,
      "  // Custom sensitivity initial values (length validated after n_sens is computed)",
      "  bool has_sens1ini = (args.tangent != nullptr);",
      "  const double* sens1ini = has_sens1ini ? args.tangent : nullptr;"
    )

    if (deriv2) {
      externC <- c(
        externC,
        "  bool has_sens2ini = (args.hessian != nullptr);",
        "  const double* sens2ini = has_sens2ini ? args.hessian : nullptr;"
      )
    } else {
      externC <- c(
        externC,
        "  if (args.hessian != nullptr)",
        "    return res.fail(cppde::RC_ILL_INPUT, \"hessian supplied but deriv2 = FALSE\");"
      )
    }

    externC <- c(externC, "")
  }

  # --- Runtime fixed parameters (must be defined before n_sens and active_idx) ---
  if (deriv) {
    externC <- c(
      externC,
      "  // Runtime fixed parameters - O(1) lookup via boolean vector",
      sprintf("  std::vector<bool> is_runtime_fixed(%d, false);  // size = n_sens_total (compile-time)", n_total_sens),
      "  if ((args.n_fixed > 0)) {",
      "    const int* fixed_ptr = args.fixed;",
      "    int n_fixed = args.n_fixed;",
      "    for (int i = 0; i < n_fixed; ++i) {",
      sprintf("      if (fixed_ptr[i] >= 0 && fixed_ptr[i] < %d) {", n_total_sens),
      "        is_runtime_fixed[fixed_ptr[i]] = true;",
      "      }",
      "    }",
      "  }",
      "  int n_runtime_fixed = std::count(is_runtime_fixed.begin(), is_runtime_fixed.end(), true);",
      ""
    )
  }

  # --- Sensitivity dimensions and index helpers (depends on is_runtime_fixed) ---
  # First-order reverse has no sensitivities but needs the adjoint's row count;
  # forward-reverse declares it in the block below.
  if (is_reverse && !deriv) {
    externC <- c(
      externC,
      sprintf("  const int n_phi_rows   = %d;  // n_states + n_params, the adjoint's rows",
              n_variables + n_params))
  }
  if (deriv) {
    externC <- c(
      externC,
      sprintf("  const int n_states     = %d;", n_variables),
      sprintf("  const int n_params_all = %d;", n_params),
      sprintf("  const int n_phi_rows   = %d;  // n_states + n_params (full Phi' row count)", n_variables + n_params),
      sprintf("  const int n_sens_total = %d;  // compile-time total (excl. compile-time fixed)", n_total_sens),
      "  // Per-call sens dimension: ncol(sens1ini) when supplied, otherwise",
      "  // n_sens_total - n_runtime_fixed under identity seeding.",
      "  const int n_sens = has_sens1ini",
      "      ? args.n_sens1_cols",
      "      : (n_sens_total - n_runtime_fixed);",
      "",
      # Gives the duals the backward sweep zero-arms a tangent width of n_sens.
      # Reverse only: forward mode keeps tangent-less temporaries without one.
      if (is_heap && is_reverse)
        "  cppde::dual_arena::width_scope _cppde_width_scope((unsigned)n_sens);"
      else character(),
      "",
      "  // active_idx[i]: compile-time sens index i -> active index in [0, n_sens), or -1 if runtime-fixed",
      "  std::vector<int> active_idx(n_sens_total, -1);",
      "  {",
      "    int k = 0;",
      "    for (int i = 0; i < n_sens_total; ++i) {",
      "      if (!is_runtime_fixed[i]) active_idx[i] = k++;",
      "    }",
      "  }",
      "",
      "  // IDX1 / IDX2 index into sens1ini / sens2ini, always the full Phi'(theta) /",
      "  // Phi''(theta) with first dim n_phi_rows (state rows, then param rows).",
      "  auto IDX1 = [n_phi_rows](int g, int v) {",
      "    return g + n_phi_rows * v;",
      "  };"
    )

    if (deriv2) {
      externC <- c(
        externC,
        "  auto IDX2 = [n_phi_rows, n_sens](int g, int v1, int v2) {",
        "    return g + n_phi_rows * (v1 + n_sens * v2);",
        "  };"
      )
    }

    # Build global_to_sens compile-time literal:
    # global index v -> sens index in [0, n_sens_total), or -1 if compile-time-fixed
    n_global <- n_variables + n_params
    fixed_global_idx <- c(fixed_initial_idx, n_variables + fixed_param_idx)
    sens_counter <- 0L
    global_to_sens_vals <- integer(n_global)
    for (v in seq_len(n_global) - 1L) {
      if (v %in% fixed_global_idx) {
        global_to_sens_vals[v + 1L] <- -1L
      } else {
        global_to_sens_vals[v + 1L] <- sens_counter
        sens_counter <- sens_counter + 1L
      }
    }
    global_to_sens_literal <- paste(global_to_sens_vals, collapse = ", ")

    externC <- c(
      externC,
      "",
      "  // global_to_sens[v]: global index v -> compile-time sens index, or -1 if compile-time-fixed",
      sprintf("  static const int global_to_sens_arr[%d] = {%s};", n_global, global_to_sens_literal),
      sprintf("  auto global_to_sens = [](int v) -> int { return global_to_sens_arr[v]; };"),
      "",
      "  // Validate sens1ini / sens2ini length against full Phi'/Phi'' shape",
      "  // [n_phi_rows, n_sens] and [n_phi_rows, n_sens, n_sens] respectively.",
      "  if (has_sens1ini && args.n_sens1 != n_phi_rows * n_sens) {",
      "    char _m[256];",
      "    snprintf(_m, sizeof(_m), \"tangent has wrong length: expected n_phi_rows * n_sens = %d * %d = %d, got %d\", n_phi_rows, n_sens, n_phi_rows * n_sens, args.n_sens1);",
      "    return res.fail(cppde::RC_ILL_INPUT, _m);",
      "  }"
    )

    if (deriv2) {
      externC <- c(
        externC,
        "  if (has_sens2ini && args.n_sens2 != n_phi_rows * n_sens * n_sens) {",
        "    char _m[256];",
        "    snprintf(_m, sizeof(_m), \"hessian has wrong length: expected n_phi_rows * n_sens^2 = %d * %d^2 = %d, got %d\", n_phi_rows, n_sens, n_phi_rows * n_sens * n_sens, args.n_sens2);",
        "    return res.fail(cppde::RC_ILL_INPUT, _m);",
        "  }",
        "  if (has_sens2ini && !has_sens1ini)",
        "    return res.fail(cppde::RC_ILL_INPUT, \"hessian requires tangent (Phi'' without Phi' is inconsistent)\");"
      )
    }

    externC <- c(externC, "")
  }

  # --- Slab-bind state and parameter tangents -------------------------------
  # On the heap-AD path every state and parameter tangent points into one
  # contiguous slab block per vector; for every other value type it is a stub.
  if (deriv) {
    externC <- c(
      externC,
      sprintf("  cppde::detail::tangent_slab<%s> _x_slab;", numType),
      sprintf("  cppde::detail::tangent_slab<%s> _full_params_slab;", numType),
      "  if (n_sens > 0) {",
      sprintf("    _x_slab.prime(x, static_cast<unsigned>(%d), static_cast<unsigned>(n_sens));",
              n_variables),
      sprintf("    _full_params_slab.prime(full_params, static_cast<unsigned>(%d), static_cast<unsigned>(n_sens));",
              n_variables + n_params),
      "  }",
      ""
    )
  }

  # --- initialize states ---
  externC <- c(
    externC,
    "  // initialize variables",
    sprintf("  for (int i = 0; i < %d; ++i) {", n_variables),
    "    bool is_fixed = false;",
    "    (void)is_fixed;  // suppress unused warning"
  )

  if (deriv && length(fixed_initial_idx) > 0) {
    externC <- c(
      externC,
      sprintf(
        "    is_fixed = (%s);",
        paste(sprintf("i == %d", fixed_initial_idx), collapse = " || ")
      )
    )
  }

  if (deriv2) {
    externC <- c(
      externC,
      "    x[i].x().x() = args.params[i];",
      "    if (!is_fixed) {",
      "      int si = global_to_sens(i);  // compile-time sens index (-1 if compile-time-fixed)",
      "      int ai = (si >= 0) ? active_idx[si] : -1;  // active index (-1 if any-fixed)",
      "      if (ai >= 0) {",
      "        // First-order sensitivities (inner layer): seed from Phi' or identity",
      "        if (has_sens1ini) {",
      "          if (n_sens > 0) {  // M=0 under reparam: leave F default (no propagation)",
      sprintf("            x[i].x().diff(0%s);  // allocate n_sens components", dyn_arg),
      "            for (int av = 0; av < n_sens; ++av)",
      "              x[i].x().d(av) = sens1ini[IDX1(i, av)];",
      "          }",
      "        } else {",
      sprintf("          x[i].x().diff(ai%s);  // identity: d(ai) = 1", dyn_arg),
      "        }",
      "        // Second-order (outer layer): seed from Phi'' or zeros. diff() zeros the",
      "        // tangents, so it runs once per layer and .d() writes the values.",
      "        if (has_sens2ini) {",
      "          if (n_sens > 0) {",
      sprintf("            x[i].diff(0%s);  // arm outer m_depend", dyn_arg),
      "            for (int av1 = 0; av1 < n_sens; ++av1) {",
      sprintf("              x[i].d(av1).diff(0%s);  // arm inner m_depend of m_diff[av1]", dyn_arg),
      "              x[i].d(av1).x() = sens1ini[IDX1(i, av1)];  // first-order value",
      "              for (int av2 = 0; av2 < n_sens; ++av2)",
      "                x[i].d(av1).d(av2) = sens2ini[IDX2(i, av1, av2)];",
      "            }",
      "          }",
      "        } else {",
      sprintf("          x[i].diff(ai%s);  // identity/allocate outer (inner m_depend stays false)", dyn_arg),
      "        }",
      "      }",
      "    }"
    )
  } else if (deriv) {
    externC <- c(
      externC,
      "    x[i] = args.params[i];",
      "    if (!is_fixed) {",
      "      int si = global_to_sens(i);  // compile-time sens index (-1 if compile-time-fixed)",
      "      int ai = (si >= 0) ? active_idx[si] : -1;  // active index (-1 if any-fixed)",
      "      if (ai >= 0) {",
      "        if (has_sens1ini) {",
      "          if (n_sens > 0) {  // M=0 under reparam: leave F default",
      "            // Seed from Phi'(theta): row i of sens1ini",
      sprintf("            x[i].diff(0%s);  // allocate n_sens components", dyn_arg),
      "            for (int av = 0; av < n_sens; ++av)",
      "              x[i].d(av) = sens1ini[IDX1(i, av)];",
      "          }",
      "        } else {",
      sprintf("          x[i].diff(ai%s);  // identity: d(ai) = 1", dyn_arg),
      "        }",
      "      }",
      "    }"
    )
  } else {
    externC <- c(externC, "    x[i] = args.params[i];")
  }

  externC <- c(
    externC,
    "    full_params[i] = x[i];",
    "  }",
    "",
    "  // initialize parameters",
    sprintf("  for (int i = 0; i < %d; ++i) {", n_params),
    sprintf("    int param_index = %d + i;", n_variables),
    "    bool is_fixed = false;",
    "    (void)is_fixed;  // suppress unused warning"
  )

  if (deriv && length(fixed_param_idx) > 0) {
    externC <- c(
      externC,
      sprintf(
        "    is_fixed = (%s);",
        paste(sprintf("i == %d", fixed_param_idx), collapse = " || ")
      )
    )
  }

  if (deriv2) {
    externC <- c(
      externC,
      "    int global_idx = n_states + i;",
      "    full_params[param_index].x().x() = args.params[param_index];",
      "    if (!is_fixed) {",
      "      int si = global_to_sens(global_idx);  // compile-time sens index",
      "      int ai = (si >= 0) ? active_idx[si] : -1;  // active index",
      "      if (ai >= 0) {",
      "        // First-order (inner layer): seed from Phi' or identity fallback",
      "        if (has_sens1ini) {",
      "          if (n_sens > 0) {  // M=0 under reparam: leave F default",
      sprintf("            full_params[param_index].x().diff(0%s);  // allocate n_sens components", dyn_arg),
      "            for (int av = 0; av < n_sens; ++av)",
      "              full_params[param_index].x().d(av) = sens1ini[IDX1(global_idx, av)];",
      "          }",
      "        } else {",
      sprintf("          full_params[param_index].x().diff(ai%s);  // identity: dp_i/dp_j = delta_ij", dyn_arg),
      "        }",
      "        // Second-order (outer layer): see note in state-seed block.",
      "        if (has_sens2ini) {",
      "          if (n_sens > 0) {",
      sprintf("            full_params[param_index].diff(0%s);  // arm outer m_depend", dyn_arg),
      "            for (int av1 = 0; av1 < n_sens; ++av1) {",
      sprintf("              full_params[param_index].d(av1).diff(0%s);  // arm inner m_depend", dyn_arg),
      "              full_params[param_index].d(av1).x() = sens1ini[IDX1(global_idx, av1)];",
      "              for (int av2 = 0; av2 < n_sens; ++av2)",
      "                full_params[param_index].d(av1).d(av2) = sens2ini[IDX2(global_idx, av1, av2)];",
      "            }",
      "          }",
      "        } else {",
      sprintf("          full_params[param_index].diff(ai%s);  // identity/allocate outer", dyn_arg),
      "        }",
      "      }",
      "    }"
    )
  } else if (deriv) {
    externC <- c(
      externC,
      "    int global_idx = n_states + i;",
      "    full_params[param_index] = args.params[param_index];",
      "    if (!is_fixed) {",
      "      int si = global_to_sens(global_idx);  // compile-time sens index",
      "      int ai = (si >= 0) ? active_idx[si] : -1;  // active index",
      "      if (ai >= 0) {",
      "        if (has_sens1ini) {",
      "          if (n_sens > 0) {  // M=0 under reparam: leave F default",
      "            // Seed from Phi'(theta): row n_states + i of sens1ini",
      sprintf("            full_params[param_index].diff(0%s);  // allocate n_sens components", dyn_arg),
      "            for (int av = 0; av < n_sens; ++av)",
      "              full_params[param_index].d(av) = sens1ini[IDX1(global_idx, av)];",
      "          }",
      "        } else {",
      "          // Identity fallback: dp_i/dp_j = delta_{ij}",
      sprintf("          full_params[param_index].diff(ai%s);", dyn_arg),
      "        }",
      "      }",
      "    }"
    )
  } else {
    externC <- c(externC, "    full_params[param_index] = args.params[param_index];")
  }

  externC <- c(externC, "  }", "")
  # --- Forcing Initialization ---
  externC <- c(externC, forcing_init_code, "")

  externC <- c(externC,
               "  // --- Copy integration times ---",
               "  std::vector<double> times_dbl(args.times, args.times + args.n_times);",
               ""
  )

  if (includeTimeZero) {
    externC <- c(externC,
                 "  // ensure time zero is included",
                 "  if (std::find(times_dbl.begin(), times_dbl.end(), 0.0) == times_dbl.end()) {",
                 "    times_dbl.push_back(0.0);",
                 "  }",
                 ""
    )
  }

  externC <- c(externC,
               "  // sort times ascending and remove duplicates",
               "  std::sort(times_dbl.begin(), times_dbl.end());",
               "  times_dbl.erase(std::unique(times_dbl.begin(), times_dbl.end()), times_dbl.end());",
               "",
               "  // convert to AD vector",
               sprintf("  std::vector<%s> times;", numType),
               "  times.reserve(times_dbl.size());",
               "  for (double tval : times_dbl) {",
               "    times.emplace_back(tval);",
               "  }",
               "",
               "  // storage for results",
               sprintf("  std::vector<%s> result_times;", numType),
               sprintf("  std::vector<%s> y;", numType),
               "  result_times.reserve(times_dbl.size());",
               sprintf("  y.reserve(times_dbl.size() * %d);", n_variables),
               "",
               "  // --- Event containers ---",
               sprintf("  std::vector<FixedEvent<cppde::vector_t<%s>, %s>> fixed_events;", numType, numType),
               sprintf("  std::vector<RootEvent<cppde::vector_t<%s>, %s>> root_events;", numType, numType)
  )

  # Insert event code from Python
  if (event_code != "") {
    externC <- c(externC,
                 if (is_reverse) "  build_events(full_params, F, fixed_events, root_events);"
                 else event_code)
  }
  # The modes of the state switches live as long as the solve and the sweep after it.
  if (n_modes > 0L) {
    externC <- c(externC,
                 "",
                 "  // Modes of the state switches, read by every function of the model.",
                 sprintf("  signed char _switch_mode[%d] = {0};", n_modes),
                 sprintf("  cppde::switch_mode_scope _cppde_mode_scope(_switch_mode, %d);", n_modes),
                 "  cppde::detail::init_switch_modes(root_events, x, times.front());")
  }

  # Note: rootfunc_code is inserted later, after sys is defined

  # --- Integration setup ---
  # Dense or sparse LU, Rosenbrock4 or one of the two multistep methods, which
  # instantiate the same cppde::multistepper. NDF against BDF is a runtime flag.

  # Generate the C++ stepper type for value type V and LU pattern J.
  # Only meaningful for is_multistep(method), callers on the rb4 path
  # never invoke this helper.
  make_stepper_type <- function(V, J) {
    method_enum <- switch(method,
      "bdf"   = "cppde::multistep_method::bdf",
      "adams" = "cppde::multistep_method::adams",
      stop(sprintf("internal: unhandled multistep method '%s'", method))
    )
    sprintf("cppde::multistepper<%s, %s, %s>", method_enum, V, J)
  }

  # The AD scalars a stepper may be instantiated on. Multistep types are built
  # only for is_multistep(method), since make_stepper_type() errors otherwise.
  ad1 <- "cppde::dual<double>"
  ad2 <- "cppde::dual2nd<double>"

  ms_double <- ms_AD <- ms_AD2 <- NULL
  if (use_sparse) {
    rb4_double <- "rosenbrock4<double, sparse_lu_tag>"
    rb4_AD     <- sprintf("rosenbrock4<%s, sparse_lu_tag>", ad1)
    rb4_AD2    <- sprintf("rosenbrock4<%s, sparse_lu_tag>", ad2)
    if (is_multistep(method)) {
      ms_double <- make_stepper_type("double", "sparse_lu_tag")
      ms_AD     <- make_stepper_type(ad1,      "sparse_lu_tag")
      ms_AD2    <- make_stepper_type(ad2,      "sparse_lu_tag")
    }
  } else {
    rb4_double <- "rosenbrock4<double>"
    rb4_AD     <- sprintf("rosenbrock4<%s>", ad1)
    rb4_AD2    <- sprintf("rosenbrock4<%s>", ad2)
    if (is_multistep(method)) {
      ms_double <- make_stepper_type("double", "cppde::dense_lu_tag")
      ms_AD     <- make_stepper_type(ad1,      "cppde::dense_lu_tag")
      ms_AD2    <- make_stepper_type(ad2,      "cppde::dense_lu_tag")
    }
  }
  # Tsit5 stepper types (no Jacobian pattern, explicit method)
  tsit5_double <- "cppde::tsit5<double>"
  tsit5_AD     <- sprintf("cppde::tsit5<%s>", ad1)
  tsit5_AD2    <- sprintf("cppde::tsit5<%s>", ad2)

  # First-order reverse integrates and sweeps in plain double, forward-reverse
  # in the first-order dual.
  rev_num_type <- if (second_reverse) numType else "double"
  rev_stepper_type <- if (is_reverse) {
    if (second_reverse) {
      if (is_multistep(method)) ms_AD else if (method == "tsit5") tsit5_AD else rb4_AD
    } else {
      if (is_multistep(method)) ms_double
      else if (method == "tsit5") tsit5_double
      else rb4_double
    }
  } else NULL

  # Whether step-size control reads the tangents: sensErrCon of the solve, under
  # every derivMode.
  sens_err_con_arg <- "args.sens_err_con"

  if (is_multistep(method)) {
    # ---- Multistep stepper (bdf / adams) ----
    # cppde::multistepper_controller is templated on the stepper type and works
    # with any multistepper instantiation.
    ms_type <- if (deriv2) ms_AD2 else if (deriv) ms_AD else ms_double
    stepper_setup_lines <- c(
      sprintf("  controlledStepper.stepper().set_use_ndf_kappa(%s);",
              if (useNDF) "true" else "false"),
      sprintf("  controlledStepper.stepper().set_sens_err_con(%s);",
              sens_err_con_arg),
      "  controlledStepper.stepper().set_max_order(args.max_order);",
      "  controlledStepper.stepper().set_stald(args.stald);",
      # Slab priming for any AD path, a no-op for non-AD and nested-AD types.
      # Emitted before the std::move into denseStepper.
      if (deriv) {
        "  controlledStepper.prepare_sensitivities(static_cast<unsigned>(n_sens));"
      } else {
        character()
      }
    )
    # Termination argument for equilibrate (empty string when not used)
    is_equilibrate <- identical(tolower(rootfunc), "equilibrate")
    termination_arg <- if (is_equilibrate) ", ss_termination" else ""

    # Multistep methods always use the Nordsieck dense output.
    stepper_line <- paste(
      c(sprintf("  auto controlledStepper = cppde::multistepper_controller<%s>(abstol, reltol);",
                ms_type),
        stepper_setup_lines,
        "  auto denseStepper = cppde::multistepper_dense_output<decltype(controlledStepper)>(std::move(controlledStepper));"),
      collapse = "\n"
    )
    rev_arg <- if (is_reverse)
      sprintf("%s, std::ref(_rev_coll), _rev_coll.event_observer()",
              if (nzchar(termination_arg)) "" else ", nullptr") else ""
    integrate_line <- sprintf(paste0("  integrate_times_dense(denseStepper, std::make_pair(sys, jac), ",
                             "x, times.begin(), times.end(), ",
                             "dt, obs, fixed_events, root_events, checker, root_tol, maxroot, dt_est%s%s);"), termination_arg, rev_arg)
  } else {
    # ---- Single-step stepper (rb4 or tsit5) ----
    # Both use the generic onestep_controller with Gustafsson PI control.

    # Select the stepper type string based on method and AD level.
    if (method == "tsit5") {
      os_type <- if (deriv2) tsit5_AD2 else if (deriv) tsit5_AD else tsit5_double
    } else {
      # rosenbrock4
      os_type <- if (deriv2) rb4_AD2 else if (deriv) rb4_AD else rb4_double
    }

    # Termination argument for equilibrate (empty string when not used)
    is_equilibrate <- identical(tolower(rootfunc), "equilibrate")
    termination_arg <- if (is_equilibrate) ", cppde::detail::no_dt_estimator{}, ss_termination" else ""

    # Slab priming for the controlled loop. The dense path primes the wrapper
    # instead, which holds the state buffers a step reads and writes.
    onestep_prep_line <- if (deriv) {
      "  controlledStepper.prepare_sensitivities(static_cast<unsigned>(n_sens));"
    } else {
      character()
    }

    if (useDenseOutput) {
      stepper_line <- paste(
        c(sprintf("  auto controlledStepper = cppde::onestep_controller<%s>(abstol, reltol);", os_type),
          sprintf("  controlledStepper.set_sens_err_con(%s);", sens_err_con_arg),
          "  auto denseStepper = cppde::onestep_dense_output<decltype(controlledStepper)>(std::move(controlledStepper));",
          if (deriv)
            "  denseStepper.prepare_sensitivities(static_cast<unsigned>(n_sens));"
          else character()),
        collapse = "\n"
      )
      rev_arg <- if (is_reverse)
        sprintf("%s, std::ref(_rev_coll), _rev_coll.event_observer()",
                if (nzchar(termination_arg)) ""
                else ", cppde::detail::no_dt_estimator{}, nullptr") else ""
      integrate_line <- sprintf(paste0("  integrate_times_dense(denseStepper, std::make_pair(sys, jac), ",
                             "x, times.begin(), times.end(), ",
                             "dt, obs, fixed_events, root_events, checker, root_tol, maxroot%s%s);"), termination_arg, rev_arg)
    } else {
      stepper_line <- paste(
        c(sprintf("  auto controlledStepper = cppde::onestep_controller<%s>(abstol, reltol);", os_type),
          sprintf("  controlledStepper.set_sens_err_con(%s);", sens_err_con_arg),
          onestep_prep_line),
        collapse = "\n"
      )
      integrate_line <- sprintf(paste0("  integrate_times(controlledStepper, std::make_pair(sys, jac), ",
                             "x, times.begin(), times.end(), ",
                             "dt, obs, fixed_events, root_events, checker, root_tol, maxroot%s);"), termination_arg)
    }
  }

  # Both dense and sparse paths use the same Jacobian functor name.
  # Codegen produces exactly one 'struct jacobian' matching the path.
  externC <- c(externC, "",
               sprintf("  // --- Solver setup (%s LU) ---",
                       if (use_sparse) "sparse" else "dense"),
               "  double abstol = args.abstol;",
               "  double reltol = args.reltol;",
               "  double root_tol = args.roottol;",
               "  double hini = args.hini;",
               "  int maxroot = args.maxroot;",
               "  ode_system sys(full_params, F);",
               "  jacobian jac(full_params, F);",
               if (is_reverse) c(
                 "  // Checkpoint store for the reverse pass: reused from the caller, or",
                 "  // made here and freed on return unless the caller keeps it.",
                 "  rev_state* _rev_st = static_cast<rev_state*>(args.store);",
                 "  bool _rev_reuse = (_rev_st != nullptr);",
                 "  std::unique_ptr<rev_state> _rev_owned;",
                 "  if (!_rev_reuse) { _rev_owned.reset(new rev_state()); _rev_st = _rev_owned.get(); }",
                 sprintf(paste0("  else if (!_rev_st->matches(times_dbl.data(), ",
                                "(int)times_dbl.size(), args.params, %d))"),
                         n_variables + n_params),
                 "    return res.fail(cppde::RC_ILL_INPUT,",
                 "                    \"the reverse store belongs to different times or \"",
                 "                    \"parameters; drop it and let this call integrate\");",
                 "  auto& _rev_store = _rev_st->store;",
                 "  // A store this call uses up keeps only the history the sweep reads.",
                 "  if (!_rev_reuse && !args.keep_store)",
                 "    _rev_store.keep_history(args.adjoint_grid ? cppde::reverse::history_slots::all",
                 "                            : args.refine > 0 ? cppde::reverse::history_slots::start",
                 "                            : cppde::reverse::history_slots::first);",
                 "  rev_observer<decltype(_rev_store)> obs{result_times, y, _rev_store};")
               else "  observer obs(result_times, y);")

  # Insert rootfunc code from Python (after sys is defined, needed for equilibrate)
  if (rootfunc_code != "") {
    externC <- c(externC, rootfunc_code)
  }

  # --- Initial step size estimation ---
  # The multistep methods use the cvHin port, the single-step ones
  # estimate_initial_dt; both take y'' from the generated sys.ydd().
  estimator <- if (is_multistep(method)) "cppde_hin" else "estimate_initial_dt"
  estimate_dt_block <- c(
    sprintf("  // --- Determine initial dt (%s, %s) ---", method, estimator),
    sprintf("  %s dt;", numType),
    "  if (hini == 0.0) {",
    sprintf("    dt = odeint_utils::%s<%s>(", estimator, numType),
    "      sys, x, times.front(),",
    "      odeint_utils::scalar_value(times.back()),",
    sprintf("      abstol, reltol, /*sens_err_con=*/%s);", sens_err_con_arg),
    "  } else {",
    "    dt = hini;",
    "  }"
  )

  # --- Multistep methods: dt re-estimator lambda for event restarts ---
  # Handed to integrate_times as the DtEstimator, called on every restart.
  # times.back() is the upper-bound hint that keeps the remaining window in view.
  dt_est_block <- character(0)
  if (is_multistep(method)) {
    dt_est_block <- c(
      "  // --- Multistep event restart: re-estimate dt from post-event state ---",
      "  auto dt_est = [&](auto& x_ev, auto t_ev) {",
      sprintf("    return odeint_utils::cppde_hin<%s>(", numType),
      "      sys, x_ev, t_ev,",
      "      odeint_utils::scalar_value(times.back()),",
      sprintf("      abstol, reltol, %s);", sens_err_con_arg),
      "  };"
    )
  }

  rev_collector_block <- if (is_reverse) c(
    "",
    sprintf(paste0("  cppde::reverse::step_collector<decltype(denseStepper), %s, %s>",
                   "\n      _rev_coll(_rev_store, denseStepper,",
                   " odeint_utils::scalar_value(dt));"),
            rev_stepper_type, rev_num_type)) else character(0)

  externC <- c(externC,
               stepper_line, "",
               estimate_dt_block,
               dt_est_block,
               rev_collector_block,
               "",
               "  // --- Integration (catch recoverable errors for partial results) ---",
               "  std::string solver_message;",
               "  try {",
               if (is_reverse) c(
                 "    // Nothing to integrate: the store holds the run these",
                 "    // values came from, and the sweep below reads it directly.",
                 "    if (_rev_reuse) {",
                 "      result_times.assign(_rev_st->out_t.begin(), _rev_st->out_t.end());",
                 "      y.assign(_rev_st->out_y.begin(), _rev_st->out_y.end());",
                 "    } else") else character(0),
               paste0("    ", integrate_line),
               "  } catch (const cppde::no_progress_error& e) {",
               "    // The dense-output failed_step_checker throws without setting a",
               "    // return code on StepChecker; guarantee a non-zero one.",
               "    if (checker.return_code() == cppde::RC_SUCCESS)",
               "      checker.set_return_code(cppde::RC_CONV_FAILURE);",
               "    solver_message = e.what();",
               "  } catch (const std::runtime_error& e) {",
               "    // KLU factor/analyze failures and similar linear-solver issues.",
               "    checker.set_return_code(cppde::RC_LSETUP_FAIL);",
               "    solver_message = e.what();",
               "  } catch (const std::exception& e) {",
               "    // Anything else that derives from std::exception (bad_alloc,",
               "    // overflow_error from a wild RHS, ...), classify as unclassified",
               "    // but still return partial results rather than aborting R.",
               "    checker.set_return_code(cppde::RC_UNRECOGNIZED_ERR);",
               "    solver_message = e.what();",
               "  }",
               "",
               "  // --- Populate diagnostics from available state ---",
               "  if (!result_times.empty()) {",
               sprintf("    checker.set_t_reached(static_cast<double>(%s));",
                       if (deriv2) "result_times.back().x().x()"
                       else if (deriv) "result_times.back().x()"
                       else "result_times.back()"),
               "  }",
               "",
               "  const int n_out = static_cast<int>(result_times.size());",
               "  res.n_out       = n_out;",
               "  res.return_code = checker.return_code();",
               "  res.message     = solver_message;",
               "  res.accepted    = checker.n_accepted();",
               "  res.rejected    = checker.n_rejected();",
               "  res.fevals      = checker.n_fevals();",
               "  res.jevals      = checker.n_jevals();",
               "  res.setups      = checker.n_setups();",
               "  res.last_dt     = checker.last_dt();",
               "  res.last_order  = checker.last_order();",
               "  res.t_reached   = checker.t_reached();",
               "",
               "  if (n_out <= 0) {",
               "    if (res.return_code == cppde::RC_SUCCESS)",
               "      res.fail(cppde::RC_UNRECOGNIZED_ERR, \"Integration produced no output\");",
               "    return res.return_code;",
               "  }",
               ""
  )

  # --- Flatten AD results to plain double.  Must happen here: the arena
  # scope is still open, and tangents point into it.
  if (!deriv) {
    externC <- c(externC,
                 sprintf("  res.prepare_out(n_out, 0, %d, false, false);", n_variables),
                 "  for (int i = 0; i < n_out; ++i) {",
                 "    res.t_out[i] = result_times[i];",
                 sprintf("    for (int s = 0; s < %d; ++s)", n_variables),
                 sprintf("      res.v_out[i + (size_t)n_out * s] = y[i * %d + s];", n_variables),
                 "  }")
  } else if (!deriv2) {
    externC <- c(externC,
                 "  const int n_sens_out = n_sens;",
                 sprintf("  res.prepare_out(n_out, n_sens_out, %d, true, false);", n_variables),
                 "  for (int i = 0; i < n_out; ++i) {",
                 "    res.t_out[i] = result_times[i].x();",
                 sprintf("    for (int s = 0; s < %d; ++s) {", n_variables),
                 sprintf("      %s& xi = y[i * %d + s];", numType, n_variables),
                 "      res.v_out[i + (size_t)n_out * s] = xi.x();",
                 "      for (int av = 0; av < n_sens_out; ++av)",
                 sprintf("        res.s1_out[i + (size_t)n_out * (s + %d * av)] = xi.d(av);", n_variables),
                 "    }",
                 "  }")
  } else {
    externC <- c(externC,
                 "  const int n_sens_out = n_sens;",
                 sprintf("  res.prepare_out(n_out, n_sens_out, %d, true, true);", n_variables),
                 "  for (int i = 0; i < n_out; ++i) {",
                 "    res.t_out[i] = result_times[i].x().x();",
                 sprintf("    for (int s = 0; s < %d; ++s) {", n_variables),
                 sprintf("      const %s& xi = y[i * %d + s];", numType, n_variables),
                 "      res.v_out[i + (size_t)n_out * s] = xi.x().x();",
                 "      for (int av1 = 0; av1 < n_sens_out; ++av1) {",
                 sprintf("        res.s1_out[i + (size_t)n_out * (s + %d * av1)] = xi.d(av1).x();", n_variables),
                 # Only the lower triangle is kept through the steps; read both
                 # halves of the Hessian from it.
                 "        for (int av2 = 0; av2 < n_sens_out; ++av2)",
                 sprintf("          res.s2_out[i + (size_t)n_out * (s + %d * (av1 + n_sens_out * av2))] = xi.dd_at(av1, av2);", n_variables),
                 "      }",
                 "    }",
                 "  }")
  }


  # The written step adjoint serves every method and every event.
  use_written <- is_reverse
  # Both one-step families share one trajectory type.
  written_onestep <- is_explicit(method) || is_rosenbrock(method)

  # --- The backward sweep ---
  # One per cotangent column, rows indexed as the tangent (states, then parameters).
  # State rows sum the cotangents of x0 (wx0) and of the flat vector (wp).
  if (is_reverse) {
    # The transposed solve a corrector needs. An explicit method has none, and
    # a Rosenbrock stage transposes the stepper's own factorization.
    # The system as the forward run took it, sliding where a switch slides; the
    # sweep and the linear solves of the sweep read f and J from it.
    solver_decl <- c(
      "  auto _cl_sys = cppde::detail::make_sliding_system(std::make_pair(sys, jac), root_events);",
      if (written_onestep) character(0) else
        sprintf(paste0("  cppde::reverse::equation_solver<decltype(_cl_sys.second), %s, %s> ",
                       "_rev_solver(_cl_sys.second);"),
                rev_num_type, if (use_sparse) "true" else "false"))

    externC <- c(externC,
      "",
      "  // The store is only worth keeping once it holds a completed run.",
      "  if (!_rev_reuse) {",
      "    _rev_st->fp_times.assign(times_dbl.begin(), times_dbl.end());",
      "    _rev_st->fp_params.assign(args.params, args.params + n_phi_rows);",
      "    _rev_st->out_t.assign(result_times.begin(), result_times.end());",
      "    _rev_st->out_y.assign(y.begin(), y.end());",
      "  }",
      "  if (args.keep_store) {",
      "    res.store_out  = _rev_owned.release();",
      "    res.wrap_store = &rev_state_wrap;",
      "  }",
      "",
      "  // --- The backward sweep ---",
      "  // No seed with a store to keep: return the checkpoints without a sweep.",
      "  if (args.cotangent == nullptr) {",
      "    if (args.keep_store) return res.return_code;",
      "    return res.fail(cppde::RC_ILL_INPUT,",
      "                    \"a model compiled with derivMode = reverse needs a cotangent\");",
      "  }",
      "  if (args.n_seed_rows != n_out) {",
      "    char _m[192];",
      "    snprintf(_m, sizeof(_m), \"cotangent has %d rows but the run produced %d output \"",
      "             \"rows; a root event observes more times than it was asked for\",",
      "             args.n_seed_rows, n_out);",
      "    return res.fail(cppde::RC_ILL_INPUT, _m);",
      "  }",
      sprintf("  if (args.n_seed_states != %d)", n_variables),
      "    return res.fail(cppde::RC_ILL_INPUT, \"cotangent has the wrong state count\");",
      "",
      sprintf("  std::vector<%s> _theta(full_params.begin(), full_params.end());",
              rev_num_type),
      "  const int n_seed = args.n_seed_cols;",
      "  res.n_adj_rows = n_phi_rows;",
      "  res.n_adj_cols = n_seed;",
      "  res.adjoint.assign((size_t)n_phi_rows * n_seed, 0.0);",
      if (!second_reverse)
        "  if (args.refine > 0) res.correction.assign((size_t)n_seed, 0.0);"
      else character(0),
      # Forward-reverse adds one block per sensitivity direction beside the gradient.
      if (second_reverse) c(
        "  res.n_adj_derivs = n_sens;",
        "  res.adjoint2.assign((size_t)n_phi_rows * n_sens * n_seed, 0.0);")
      else character(0),
      solver_decl,
      "  if (args.adjoint_grid) {",
      "    const int _ns = (int)_rev_store.n_steps();",
      sprintf("    res.n_adj_steps = _ns;  res.n_adj_states = %d;", n_variables),
      "    res.step_t.assign((size_t)_ns, 0.0);",
      "    res.step_h.assign((size_t)_ns, 0.0);",
      "    res.eta.assign((size_t)_ns * n_seed, 0.0);",
      sprintf("    res.lambda.assign((size_t)_ns * %d * n_seed, 0.0);", n_variables),
      "    for (int k = 0; k < _ns; ++k) {",
      "      res.step_t[k] = _rev_store.step(k).t;",
      "      res.step_h[k] = _rev_store.step(k).dt;",
      "    }",
      "  }",
      sprintf("  std::vector<%s> _seed_col((size_t)n_out * %d);", rev_num_type,
              n_variables),
      if (use_written) c(
        "  {",
        if (written_onestep) c(
          sprintf("    cppde::adjoint::closed_onestep_trajectory<%s> _cl;", rev_stepper_type),
          sprintf("    %s _cl_st;", rev_stepper_type),
          # The sweep re-runs each step on this stepper, so the buffers of this stepper
          # need the tangent slab the forward one got.
          if (second_reverse)
            "    _cl_st.prepare_sensitivities(static_cast<unsigned>(n_sens));"
          else character(0))
        else c(
          sprintf("    cppde::adjoint::closed_multistep_trajectory<%s> _cl;", rev_stepper_type),
          # Under refine the sweep takes the flow between the grid points by
          # extrapolated linearly implicit Euler rather than the multistep scheme.
          if (!second_reverse)
            sprintf("    cppde::adjoint::extrapolated_flow<%s::lu_type> _flow;", rb4_double)
          else character(0)),
        "    _cl.trace_lambda(args.adjoint_grid);",
        # An exactly solved Adams-Moulton step can be unstable on a stiff model at
        # the step sizes the value run chose, so adams transposes the iterations taken.
        if (identical(method, "bdf"))
          "    _cl.set_corrector(args.reltol, args.abstol);"
        else character(0),
        if (second_reverse) character(0)
        else if (written_onestep) "    if (args.refine > 0) _cl.set_refine(args.refine * args.reltol, args.abstol, args.gradtol);"
        else "    if (args.refine > 0) _flow.set_refine(args.refine * args.reltol, args.abstol, args.gradtol);",
        "    adjoint_terms _adj_model(_theta, F);",
        "    event_adjoint_terms _eadj(_theta, F);",
        "    auto _adj = cppde::adjoint::make_sliding_adjoint(_adj_model, _eadj, _cl_sys);",
        "    auto _eadj_sl = cppde::adjoint::make_sliding_event_adjoint(_eadj, _cl_sys);",
        "    auto _cl_jmp = cppde::adjoint::make_jump_terms(",
        "        _cl_sys, _eadj_sl, fixed_events, _cl_sys.roots());",
        # Second order on a multistep method: all columns in one sweep, each step's
        # Jacobian and factorization built once for all of them.
        if (second_reverse && !written_onestep) c(
          "    if (!args.adjoint_grid) {",
          sprintf("      std::vector<std::vector<%s>> _cols((size_t)n_seed);", rev_num_type),
          sprintf("      std::vector<const %s*> _cptr((size_t)n_seed);", rev_num_type),
          "      const int _ntg = (args.curvature != nullptr && args.n_seed_tan > 0)",
          "                       ? (args.n_seed_tan < n_sens ? args.n_seed_tan : n_sens) : 0;",
          "      for (int c = 0; c < n_seed; ++c) {",
          sprintf("        _cols[c].resize((size_t)n_out * %d);", n_variables),
          "        for (int o = 0; o < n_out; ++o)",
          sprintf("          for (int i = 0; i < %d; ++i) {", n_variables),
          sprintf("            auto& _sc = _cols[c][(size_t)o * %d + i];", n_variables),
          sprintf("            _sc = args.cotangent[o + (size_t)n_out * (i + (size_t)%d * c)];", n_variables),
          "            if (_ntg > 0) {",
          "              _sc.diff(0, n_sens);",
          "              for (int v = 0; v < _ntg; ++v)",
          "                _sc.d(v) = args.curvature[o + (size_t)n_out *",
          sprintf("                    (i + (size_t)%d * ((size_t)c + (size_t)n_seed * v))];", n_variables),
          "            }",
          "          }",
          "        _cptr[c] = _cols[c].data();",
          "      }",
          "      _cl.sweep_many(_rev_store, (size_t)n_phi_rows, _cptr, _adj, _rev_solver, _cl_jmp);",
          "      for (int c = 0; c < n_seed; ++c)",
          "        for (int i = 0; i < n_phi_rows; ++i) {",
          sprintf("          %s _a = (i < %d) ? %s : _cl.wp(c)[i];", rev_num_type,
                  n_variables, "_cl.wx0(c)[i] + _cl.wp(c)[i]"),
          "          res.adjoint[i + (size_t)n_phi_rows * c] = _a.x();",
          "          const int _nd = (int)_a.size();",
          "          for (int v = 0; v < n_sens; ++v)",
          "            res.adjoint2[i + (size_t)n_phi_rows * (v + (size_t)n_sens * c)] =",
          "                (v < _nd) ? _a.d(v) : 0.0;",
          "        }",
          "#ifdef CPPDE_PROFILE",
          "      _cl.report_profile();",
          "      _rev_solver.report_profile();",
          "#endif",
          "      return res.return_code;",
          "    }")
        else character(0),
        # The refined sweep of a multistep method: every column in one sweep, the
        # chains and factorizations of each interval built once for all of them.
        if (!second_reverse && !written_onestep) c(
          "    if (args.refine > 0 && !args.adjoint_grid) {",
          sprintf("      std::vector<std::vector<%s>> _cols((size_t)n_seed);", rev_num_type),
          sprintf("      std::vector<const %s*> _cptr((size_t)n_seed);", rev_num_type),
          "      for (int c = 0; c < n_seed; ++c) {",
          sprintf("        _cols[c].resize((size_t)n_out * %d);", n_variables),
          "        for (int o = 0; o < n_out; ++o)",
          sprintf("          for (int i = 0; i < %d; ++i)", n_variables),
          sprintf("            _cols[c][(size_t)o * %d + i] =", n_variables),
          sprintf("                args.cotangent[o + (size_t)n_out * (i + (size_t)%d * c)];", n_variables),
          "        _cptr[c] = _cols[c].data();",
          "      }",
          "      _cl.sweep_flow_many(_rev_store, (size_t)n_phi_rows, _cptr, _cl_sys, _adj, _flow, _cl_jmp);",
          "      res.refine_failures += (int)_flow.refine_failures();",
          "      for (int c = 0; c < n_seed; ++c) {",
          "        res.correction[c] = _flow.correction(c);",
          sprintf("        for (int i = 0; i < %d; ++i)", n_variables),
          "          res.adjoint[i + (size_t)n_phi_rows * c] = _cl.wx0(c)[i] + _cl.wp(c)[i];",
          sprintf("        for (int j = %d; j < n_phi_rows; ++j)", n_variables),
          "          res.adjoint[j + (size_t)n_phi_rows * c] = _cl.wp(c)[j];",
          "      }",
          "      return res.return_code;",
          "    }")
        else character(0),
        "    for (int c = 0; c < n_seed; ++c) {",
        "      for (int o = 0; o < n_out; ++o)",
        sprintf("        for (int i = 0; i < %d; ++i)", n_variables),
        sprintf("          _seed_col[(size_t)o * %d + i] =", n_variables),
        sprintf("              args.cotangent[o + (size_t)n_out * (i + (size_t)%d * c)];", n_variables),
        if (second_reverse) c(
          "      if (args.curvature != nullptr && args.n_seed_tan > 0) {",
          "        const int _ntg = args.n_seed_tan < n_sens ? args.n_seed_tan : n_sens;",
          "        for (int o = 0; o < n_out; ++o)",
          sprintf("          for (int i = 0; i < %d; ++i) {", n_variables),
          sprintf("            auto& _sc = _seed_col[(size_t)o * %d + i];", n_variables),
          "            _sc.diff(0, n_sens);",
          "            for (int v = 0; v < _ntg; ++v)",
          "              _sc.d(v) = args.curvature[o + (size_t)n_out *",
          sprintf("                  (i + (size_t)%d * ((size_t)c + (size_t)n_seed * v))];", n_variables),
          "          }",
          "      }")
        else character(0),
        if (!written_onestep && !second_reverse) c(
          "      if (args.refine > 0)",
          "        _cl.sweep_flow(_rev_store, (size_t)n_phi_rows, _seed_col.data(),",
          "                       _cl_sys, _adj, _flow, _cl_jmp);",
          "      else") else character(0),
        "      _cl.sweep(_rev_store, (size_t)n_phi_rows, _seed_col.data(),",
        if (written_onestep) "                _cl_sys, _adj, _cl_st, _cl_jmp);"
        else                 "                _adj, _rev_solver, _cl_jmp);",
        if (second_reverse) character(0)
        else if (written_onestep) c(
          "      if (args.refine > 0) {",
          "        res.refine_failures += (int)_cl.refine_failures();",
          "        res.correction[c] = _cl.correction();",
          "      }")
        else c(
          "      if (args.refine > 0) {",
          "        res.refine_failures += (int)_flow.refine_failures();",
          "        res.correction[c] = _flow.correction();",
          "      }"),
        if (second_reverse) c(
          "      for (int i = 0; i < n_phi_rows; ++i) {",
          sprintf("        %s _a = (i < %d) ? %s : _cl.wp()[i];", rev_num_type,
                  n_variables, "_cl.wx0()[i] + _cl.wp()[i]"),
          "        res.adjoint[i + (size_t)n_phi_rows * c] = _a.x();",
          "        const int _nd = (int)_a.size();",
          "        for (int v = 0; v < n_sens; ++v)",
          "          res.adjoint2[i + (size_t)n_phi_rows * (v + (size_t)n_sens * c)] =",
          "              (v < _nd) ? _a.d(v) : 0.0;",
          "      }")
        else c(
          sprintf("      for (int i = 0; i < %d; ++i)", n_variables),
          "        res.adjoint[i + (size_t)n_phi_rows * c] = _cl.wx0()[i] + _cl.wp()[i];",
          sprintf("      for (int j = %d; j < n_phi_rows; ++j)", n_variables),
          "        res.adjoint[j + (size_t)n_phi_rows * c] = _cl.wp()[j];"),
        "      if (args.adjoint_grid) {",
        "        const int _ns = res.n_adj_steps;",
        if (written_onestep || !second_reverse) c(
          "        if (c == 0) {",
          "          res.step_m.assign((size_t)_ns, 1);",
          "          for (int k = 0; k < _ns && (size_t)k < _cl.refine_m().size(); ++k)",
          "            res.step_m[k] = _cl.refine_m()[k];",
          "        }") else character(0),
        "        for (int k = 0; k < _ns; ++k) {",
        sprintf("          res.eta[k + (size_t)_ns * c] = %s;",
                if (second_reverse) "_cl.eta()[k].x()" else "_cl.eta()[k]"),
        sprintf("          for (int i = 0; i < %d; ++i) {", n_variables),
        sprintf("            res.lambda[k + (size_t)_ns * (i + (size_t)%d * c)] =", n_variables),
        sprintf("                _cl.lambda()[(size_t)k * %d + i]%s;", n_variables,
                if (second_reverse) ".x()" else ""),
        "          }",
        "        }",
        "      }",
        "    }",
        "#ifdef CPPDE_PROFILE",
        "    _cl.report_profile();",
        if (!written_onestep) "    _rev_solver.report_profile();" else "",
        "#endif",
        "    return res.return_code;",
        "  }") else character(0),
      character(0))
  }

  externC <- c(externC, "  return res.return_code;")

  # --- End try/catch ---
  externC <- c(externC,
               "  } catch (const std::exception& e) {",
               "    return res.fail(cppde::RC_UNRECOGNIZED_ERR,",
               "                    std::string(\"ODE solver failed: \") + e.what());",
               "  } catch (...) {",
               "    return res.fail(cppde::RC_UNRECOGNIZED_ERR,",
               "                    \"ODE solver failed: unknown C++ exception\");",
               "  }",
               "}",
               "")

  # --- extern "C" entry points: single condition, and the OpenMP batch ---
  dflag  <- if (deriv)  "true" else "false"
  d2flag <- if (deriv2) "true" else "false"
  ## Whether `times` alone fixes the output grid, so the batch can size the
  ## results up front. An event time off the grid but inside the integration window adds a
  ## row, which the prediction counts from the event times evaluated per
  ## condition; a root event or a rootfunc is dynamic and never qualifies.
  has_root_events <- !is.null(events) && "root" %in% names(events) &&
    any(!is.na(events$root))
  fixed_grid <- !has_root_events && rootfunc_code == ""
  if (!exists("event_time_exprs", inherits = FALSE)) event_time_exprs <- NULL
  event_time_exprs <- if (is.null(event_time_exprs)) NULL else
    as.character(unlist(event_time_exprs))
  ## A model with fixed events needs the event times before the solve; without
  ## them the predicted row count is wrong for every off-grid event and
  ## pre_acquire declines, which costs the staging copy.
  if (fixed_grid && !is.null(events) && is.null(event_time_exprs))
    fixed_grid <- FALSE
  # The prealloc path writes time and variable straight into R memory and has
  # no slot for the adjoint, so a reverse model takes the long way.
  if (is_reverse) fixed_grid <- FALSE
  n_ev_times <- length(event_time_exprs)
  if (fixed_grid && n_ev_times > 0L) {
    externC <- c(
      externC,
      sprintf("static void %s_fixed_event_times(const double* params, double* out) {",
              modelname),
      sprintf("  out[%d] = %s;", seq_len(n_ev_times) - 1L, event_time_exprs),
      "}",
      "")
  }
  externC <- c(
    externC,
    sprintf('extern "C" SEXP solve_%s(SEXP argsSEXP) {', modelname),
    "  cppde::rbatch::solve_args a = cppde::rbatch::read_solve_args(argsSEXP);",
    sprintf("  return cppde::rbatch::solve_one(a, %d, %s, %s, &solve_impl);",
            n_variables, dflag, d2flag),
    "}",
    "",
    sprintf('extern "C" SEXP solve_%s_batch(SEXP condsSEXP, SEXP nthreadsSEXP) {', modelname),
    "  const int K  = Rf_length(condsSEXP);",
    "  const int nt = Rf_isNull(nthreadsSEXP) ? 0 : INTEGER(nthreadsSEXP)[0];",
    "",
    "  // Phase A: every R read and every R allocation, serially.",
    "  std::vector<cppde::rbatch::solve_args> A;",
    "  A.reserve(K);",
    "  for (int k = 0; k < K; ++k)",
    "    A.push_back(cppde::rbatch::read_solve_args(VECTOR_ELT(condsSEXP, k)));",
    "  std::vector<cppde::rbatch::solve_result> R_(K);",
    "  SEXP out = PROTECT(Rf_allocVector(VECSXP, K));",
    if (fixed_grid) paste0(
      "\n  // n_out follows from `times` and the fixed event times: allocate the\n",
      "  // results now so the workers write straight into them.\n",
      if (n_ev_times > 0L) sprintf(
        paste0("  std::vector<std::vector<double> > EV(K, std::vector<double>(%d));\n",
               "  for (int k = 0; k < K; ++k) %s_fixed_event_times(A[k].params, EV[k].data());\n"),
        n_ev_times, modelname) else "",
      sprintf("  std::vector<cppde::rbatch::pre_ctx> P = cppde::rbatch::prealloc_batch(\n      out, A, %d, %d, %s, %s, %s%s);\n",
              n_variables, n_total_sens, dflag, d2flag,
              if (includeTimeZero) "true" else "false",
              if (n_ev_times > 0L) ", &EV" else ""),
      "  for (int k = 0; k < K; ++k) {\n",
      "    R_[k].acquire = &cppde::rbatch::pre_acquire;\n",
      "    R_[k].acquire_ctx = &P[k];\n",
      "  }") else "",
    "",
    "  // Phase B: no R API, no R allocation.",
    "  cppde::rbatch::run_batch(K, nt, [&](int k) noexcept { solve_impl(A[k], R_[k]); });",
    "",
    "  // Phase C: back on the R side.",
    "  for (int k = 0; k < K; ++k) {",
    if (fixed_grid) sprintf(
      "    if (R_[k].used_sink) { cppde::rbatch::finish_prealloc(out, k, R_[k], %s, %s); continue; }",
      dflag, d2flag) else "",
    sprintf("    SEXP e = PROTECT(cppde::rbatch::build_result_sexp(R_[k], %d, %s, %s));",
            n_variables, dflag, d2flag),
    "    SET_VECTOR_ELT(out, k, e);",
    "    UNPROTECT(1);",
    "  }",
    "  cppde::rbatch::set_threads_attr(out, K, nt);",
    "  UNPROTECT(1);",
    "  return out;",
    "}")

  externC <- paste(externC, collapse = "\n")

  # --- Write C++ file ---
  if (!dir.exists(outdir)) {
    stop("outdir does not exist: ", outdir)
  }

  filename <- file.path(outdir, paste0(modelname, ".cpp"))

  # Warn if file already exists
  if (file.exists(filename)) {
    message("Overwriting existing file: ", normalizePath(filename, winslash = "/", mustWork = FALSE))
  }

  # A reverse model wraps the event code in build_events(), typed on the reverse
  # scalar, which solve_impl calls in place of the inline event code.
  event_builder <- function(V, code) {
    if (!nzchar(code)) return(character(0))
    c("",
      sprintf("static void build_events(const cppde::vector_t<%s>& full_params,", V),
      sprintf("                         const std::vector<const cppde::PchipForcing<%s>*>& F,", V),
      sprintf("                         std::vector<FixedEvent<cppde::vector_t<%s>, %s> >& fixed_events,", V, V),
      sprintf("                         std::vector<RootEvent<cppde::vector_t<%s>, %s> >& root_events)", V, V),
      "{",
      "  (void)full_params; (void)F; (void)fixed_events; (void)root_events;",
      code,
      "}")
  }

  reverse_block <- if (is_reverse) c(
    "",
    "// Checkpoints of one reverse solve, reusable by the next at the same theta.",
    "// The fingerprint rejects a store from different times or parameters.",
    "struct rev_state {",
    sprintf("  cppde::reverse::trajectory_store<%s, %s> store;", rev_stepper_type,
            rev_num_type),
    sprintf("  std::vector<%s> out_t, out_y;", rev_num_type),
    "  std::vector<double> fp_times, fp_params;",
    "  bool matches(const double* t, int nt, const double* p, int np) const {",
    "    if ((int)fp_times.size() != nt || (int)fp_params.size() != np) return false;",
    "    for (int i = 0; i < nt; ++i) if (fp_times[i] != t[i]) return false;",
    "    for (int i = 0; i < np; ++i) if (fp_params[i] != p[i]) return false;",
    "    return true;",
    "  }",
    "};",
    "",
    "static void rev_state_finalizer(SEXP p) {",
    "  if (TYPEOF(p) != EXTPTRSXP) return;",
    "  delete static_cast<rev_state*>(R_ExternalPtrAddr(p));",
    "  R_ClearExternalPtr(p);",
    "}",
    "",
    "// Built here rather than in cppde_r_batch.hpp: the store's type comes from",
    "// the model's stepper, so only this translation unit can free it. The finalizer",
    "// also sits in the protected slot, where releaseStore() calls it before the GC.",
    "static SEXP rev_state_wrap(void* q) {",
    "  SEXP fn = PROTECT(R_MakeExternalPtrFn((DL_FUNC) rev_state_finalizer, R_NilValue, R_NilValue));",
    "  SEXP p = PROTECT(R_MakeExternalPtr(q, Rf_install(\"cppde_rev_state\"), fn));",
    "  R_RegisterCFinalizerEx(p, rev_state_finalizer, TRUE);",
    "  UNPROTECT(2);",
    "  return p;",
    "}",
    "",
    "// The forward observer plus a record of each observation time in the store.",
    "template<class Store>",
    "struct rev_observer {",
    sprintf("  std::vector<%s>& times;", rev_num_type),
    sprintf("  std::vector<%s>& y;", rev_num_type),
    "  Store& store;",
    "",
    sprintf("  void operator()(const cppde::vector_t<%s>& x, const %s& t) {",
            rev_num_type, rev_num_type),
    "    store.observe(odeint_utils::scalar_value(t), x);",
    "    times.push_back(t);",
    "    for (size_t i = 0; i < x.size(); ++i) y.push_back(x[i]);",
    "  }",
    "};",
    event_builder(rev_num_type, event_code)) else character(0)

  ## Large dual models compile without GCC's RTL GCSE.
  no_gcse <- if (numLevel > 0L &&
                 sum(nchar(c(ode_code, jac_code, adj_code, event_code))) > 40000L)
    c("#if defined(__GNUC__) && !defined(__clang__)",
      "#pragma GCC optimize (\"no-gcse\")", "#endif", "")

  cpp_text <- c(
    paste0("/** Code auto-generated by cppDE ", as.character(utils::packageVersion("cppDE")), " **/"),
    "", includings, "", usings, "", no_gcse, "namespace {",
    if (nzchar(data_code)) c(data_code, "") else character(0),
    ode_code, "", jac_code,
    if (is_reverse) c("", adj_code) else character(0),
    if (nzchar(event_adj_code)) c("", event_adj_code) else character(0),
    "", observer_code,
    reverse_block,
    "", "}", "", externC
  )

  writeLines(cpp_text, filename, useBytes = TRUE)

  if (verbose) message("Wrote: ", normalizePath(filename, winslash = "/", mustWork = FALSE))

  # --- Attach attributes ---
  attr(modelname, "equations")     <- rhs
  attr(modelname, "srcfile")       <- normalizePath(filename, winslash = "/", mustWork = FALSE)
  attr(modelname, "variables")     <- variables
  attr(modelname, "parameters")    <- params
  attr(modelname, "forcings")      <- forcings
  attr(modelname, "events")        <- events
  attr(modelname, "rootfunc")      <- rootfunc
  attr(modelname, "fixed")         <- c(fixed_initials, fixed_params)
  attr(modelname, "deriv")         <- deriv
  attr(modelname, "deriv2")        <- deriv2
  attr(modelname, "derivMode")     <- derivMode
  attr(modelname, "sparse")        <- use_sparse
  attr(modelname, "method")        <- method
  attr(modelname, "useNDF")        <- useNDF
  attr(modelname, "solveAbi")      <- .solveAbi
  # Dimension names: under reparameterization the sens columns are theta slots.
  # The sens dim defaults to model-parameter names; solveODE() overrides it per
  # call when the tangent has a full Phi' shape.
  if (deriv) {
    attr(modelname, "dimNames") <- list(
      time = "time",
      variable = variables,
      sens = c(sens_initials, sens_params)
    )
  } else {
    attr(modelname, "dimNames") <- list(
      time = "time",
      variable = variables
    )
  }

  # --- Build compile arguments ---
  # Flags, not defines in the source: the headers read them, and every
  # translation unit of a joint compile() must see the same header code.
  compile_args <- character(0)
  if (isTRUE(profile))   compile_args <- c(compile_args, "-DCPPDE_PROFILE")
  if (isTRUE(stepTrace)) compile_args <- c(compile_args, "-DCPPDE_STEP_TRACE")

  # KLU auto-tuning: pass codegen-determined settings as compile-time defines
  klu_settings <- codegen_result$klu_settings
  if (!is.null(klu_settings)) {
    klu_btf <- if (isTRUE(klu_settings$use_btf)) 1L else 0L
    klu_ord <- as.integer(klu_settings$ordering)
    compile_args <- c(compile_args,
                      sprintf("-DKLUBTF=%d", klu_btf),
                      sprintf("-DKLUAMD=%d", klu_ord))
    if (verbose) {
      message(sprintf("  KLU settings (codegen): BTF=%s, ordering=%s (nblocks=%d, cv=%.2f)",
                      if (klu_btf) "on" else "off",
                      klu_settings$ordering_name,
                      as.integer(klu_settings$nblocks),
                      klu_settings$cv_row_degree))
    }
  }

  # Record OpenMP on the model, not just inside compile(): a consumer that
  # builds the shared object itself (dMod) takes the compiler flags from these
  # attributes, and without them the batch entry compiles to a serial loop.
  if (isTRUE(cvodeConfig$openmp_available)) {
    compile_args <- c(compile_args, cvodeConfig$openmp_cxxflags)
    attr(modelname, "linkArgs") <- cvodeConfig$openmp_libs
  }

  attr(modelname, "compileArgs") <- paste(compile_args, collapse = " ")

  if (compile) {
    compile(modelname, verbose = verbose)
  }
  return(modelname)
}
