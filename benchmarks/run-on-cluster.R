#!/usr/bin/env Rscript

## =====================================================================
##  run-on-cluster.R: submit the benchmark to a SLURM cluster via dMod2.
## =====================================================================

##      Rscript benchmarks/run-on-cluster.R --dry-run
##      Rscript benchmarks/run-on-cluster.R --machine you@helix --submit
##      Rscript benchmarks/run-on-cluster.R --collect --jobname cppde_full
##      Rscript benchmarks/run-on-cluster.R --machine helix --submit --split cell \
##        --cores 1 --bench-cores 1 --mem-per-core 8 --walltime 01:00:00

##  The problems are parsed locally and travel inside the transferred workspace,
##  so a compute node needs only cppDE, dMod2 and a C++ compiler. Each array task
##  takes one shard of the problem list and returns the rows of that shard, merged here.

##  Array tasks land on whatever nodes SLURM has free, so ratios stay valid,
##  both solvers of a cell running in one task, while absolute milliseconds are
##  comparable within a shard only. Every row records the node name and CPU.

##  Request whole nodes (`--cores` = the core count) if the absolute numbers
##  matter; otherwise a co-tenant job shows up in them.

suppressPackageStartupMessages({
  library(cppDE)
  if (!requireNamespace("dMod2", quietly = TRUE))
    stop("dMod2 is required for cluster submission")
})

ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) normalizePath(file.path(dirname(f[1]), "..")) else getwd()
})
source(file.path(ROOT, "benchmarks", "R", "harness.R"))
bench_source(file.path(ROOT, "benchmarks", "R"))

## ---------------------------------------------------------------------
##  Options
## ---------------------------------------------------------------------

OPT <- list(
  jobname      = "cppde_bench",
  machine      = "helix",
  partition    = "cpu-single",    # set in the Helix template; unused with --jobscript
  jobscript    = "",              # SLURM template; "" = dMod2's Helix template
  cores        = "64",            # cores requested from SLURM (a whole node)
  `bench-cores` = "12",           # benchmark workers actually used
  `mem-per-core` = "2",           # GB per requested core
  walltime     = "08:00:00",
  shards       = "8",
  split        = "shard",         # "shard": balanced shards; "cell": one task per problem and mode
  tier         = "full",
  modes        = "nosens,sens1,sens2",
  conditions   = "1",
  `max-states` = "400",
  `max-sens`   = "32",
  `max-sens2`  = "10",           # forward-forward directions
  `max-sens2-fr` = "32",          # forward-reverse directions
  `max-states-sens2` = "30",      # second order only up to this many states
  `max-states-ff` = "10",         # forward-forward only up to this many states
  `reverse-from` = "120",         # first order in reverse from this many parameters
  models       = "",              # comma-separated name fragments; "" runs the tier
  tol          = "default",
  nrep         = "5",
  `min-time`   = "0.25",
  `sparse-sweep` = "TRUE",
  `max-density` = "0.25",
  `min-sweep-states` = "8",
  ## Memory guards (R/harness.R) as a second line: SLURM already reserves the
  ## node's memory, so what these buy is that a model too large for the allocation
  ## fails to build and is skipped rather than the whole task canceled.
  `compile-slots` = "",           # "" = min(bench-cores, 4); 0 disables
  `max-compile-gb` = "8",
  `max-worker-gb` = "",           # needs the `unix` package on the nodes
  outdir       = file.path(ROOT, "benchmarks", "results"),
  `petab-root` = file.path(ROOT, "benchmarks", "cache", "petab", "problems"),
  ## Library paths put in front on the nodes, comma separated, for a development
  ## installation next to the default one; "" uses the default library.
  libs         = "",
  ## Python interpreter with sympy on the nodes, set as RETICULATE_PYTHON; "" lets
  ## reticulate provision one, which races when many tasks start at once.
  python       = "",
  `dry-run`    = "FALSE",
  submit       = "FALSE",
  collect      = "FALSE",
  help         = "FALSE")

args <- commandArgs(trailingOnly = TRUE)
SET <- character(0)
i <- 1L
while (i <= length(args)) {
  k <- sub("^--", "", args[i])
  if (identical(k, "no-sparse-sweep")) {
    OPT$`sparse-sweep` <- "FALSE"; SET <- c(SET, "sparse-sweep"); i <- i + 1L; next }
  if (k %in% c("dry-run", "submit", "collect", "sparse-sweep", "help")) {
    OPT[[k]] <- "TRUE"; SET <- c(SET, k); i <- i + 1L; next }
  if (grepl("=", k)) { kv <- strsplit(k, "=", fixed = TRUE)[[1L]]
    OPT[[kv[1L]]] <- paste(kv[-1L], collapse = "="); SET <- c(SET, kv[1L])
    i <- i + 1L; next }
  if (!k %in% names(OPT)) stop("unknown option --", k)
  OPT[[k]] <- args[i + 1L]; SET <- c(SET, k); i <- i + 2L
}
tf <- function(x) isTRUE(as.logical(x))

if (tf(OPT$help)) {
  cat("\nSubmit the cppDE benchmark to a SLURM cluster via dMod2.\n\n")
  cat(sprintf("  --%-14s [%s]\n", names(OPT), unlist(OPT)), sep = "")
  cat("\n  --dry-run   build the shards locally and report, submit nothing",
      "\n  --submit    build, transfer and submit",
      "\n  --collect   fetch results of an earlier --submit and merge them",
      "\n  --jobscript a job script template, see ?dMod2::distributedComputing;",
      "\n              \"\" uses dMod2's Helix template with --partition\n\n")
  quit(save = "no")
}

## distributedComputing() keeps a job's manifest in the working directory it was
## submitted from, so --submit and --collect both run in JOBDIR. Paths given on
## the command line are resolved before that.
JOBDIR <- file.path(ROOT, "benchmarks", "results", ".jobs")
OPT$outdir       <- normalizePath(OPT$outdir, mustWork = FALSE)
OPT$`petab-root` <- normalizePath(OPT$`petab-root`, mustWork = FALSE)
if (nzchar(OPT$jobscript)) OPT$jobscript <- normalizePath(OPT$jobscript, mustWork = FALSE)

n_shards <- as.integer(OPT$shards)
cores    <- as.integer(OPT$cores)          # SLURM allocation
bench_cores <- as.integer(OPT$`bench-cores`)

## Requesting the whole node but running fewer workers is deliberate: booking
## every core keeps co-tenants off, which is what makes a wall-clock number mean
## anything, while a dozen workers keep the job inside the node's memory.

## Generating and compiling a large model peaks in the gigabytes, so a full node
## at 2 GB per core holds about a dozen of them, not sixty-four.
if (bench_cores > cores) stop("--bench-cores cannot exceed --cores")
mem_per_worker <- cores * as.numeric(OPT$`mem-per-core`) / bench_cores
if (mem_per_worker < 6)
  warning(sprintf("only %.1f GB per benchmark worker; large models peak near 8 GB",
                  mem_per_worker), call. = FALSE, immediate. = TRUE)

if (!nzchar(OPT$`compile-slots`))
  OPT$`compile-slots` <- as.character(min(bench_cores, 4L))
compile_slots  <- as.integer(OPT$`compile-slots`)
max_compile_gb <- suppressWarnings(as.numeric(OPT$`max-compile-gb`))
max_worker_gb  <- if (nzchar(OPT$`max-worker-gb`))
  suppressWarnings(as.numeric(OPT$`max-worker-gb`)) else 0
if (is.na(compile_slots) || compile_slots < 0L)
  stop("--compile-slots must be a non-negative integer")
if (is.na(max_compile_gb) || is.na(max_worker_gb))
  stop("--max-compile-gb and --max-worker-gb must be numbers")

## One task owns the node here, so the ceiling the guards impose has to
## fit the allocation rather than the machine.
if (compile_slots > 0 && max_compile_gb > 0 &&
    compile_slots * max_compile_gb > cores * as.numeric(OPT$`mem-per-core`))
  warning(sprintf(paste("%d compile slot(s) at %g GB exceed the %g GB requested",
                        "from SLURM; the allocation, not the guard, will decide"),
                  compile_slots, max_compile_gb,
                  cores * as.numeric(OPT$`mem-per-core`)),
          call. = FALSE, immediate. = TRUE)


## ---------------------------------------------------------------------
##  Collect mode: fetch an earlier submission and merge
## ---------------------------------------------------------------------

if (tf(OPT$collect)) {
  ## The submission's own options are replayed from disk, so --collect
  ## needs nothing but the job name.  Anything given on the command line
  ## still wins, for the case where the record is missing or stale.
  rec <- file.path(JOBDIR, paste0(OPT$jobname, ".rds"))
  if (file.exists(rec)) {
    saved <- readRDS(rec)
    for (k in names(saved)) if (!k %in% SET) OPT[[k]] <- saved[[k]]
    n_shards <- as.integer(OPT$shards)
    bench_cores <- as.integer(OPT$`bench-cores`)
    cat(sprintf("replaying submission record: tier %s, modes %s, %d shard(s)\n",
                OPT$tier, OPT$modes, n_shards))
  } else {
    cat("no submission record found; the run is labelled with the options",
        "given on the command line.\n")
  }
  setwd(JOBDIR)
  job <- dMod2::distributedComputing(NULL, jobname = OPT$jobname, recover = TRUE)
  if (!job$check()) message("note: the cluster reports the job as incomplete; ",
                            "merging whatever has arrived")
  res <- job$get(combine = FALSE)
  for (k in seq_along(res)) {
    if (is.null(res[[k]]))
      cat(sprintf("  shard %d: no result\n", k))
    else if (inherits(res[[k]], "try-error"))
      cat(sprintf("  shard %d failed: %s\n", k,
                  sub("\n.*", "", conditionMessage(attr(res[[k]], "condition")))))
  }
  parts <- Filter(function(x) is.data.frame(x) && nrow(x), res)
  if (!length(parts)) stop("no data frames came back from the cluster")
  df <- do.call(rbind, parts)
  tag <- paste0(format(Sys.time(), "%Y%m%d-%H%M%S"), "_", OPT$tier,
                "_cluster_c", bench_cores, "_", gsub(",", "-", OPT$modes))
  out <- file.path(OPT$outdir, tag)
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  utils::write.csv(df, file.path(out, "results.csv"), row.names = FALSE)
  write_run_readme(df, out, list(
    tag = tag, tier = OPT$tier, modes = OPT$modes, cores = bench_cores,
    nrep = OPT$nrep, date = format(Sys.time()),
    options = paste(sprintf("%s=%s", names(OPT), unlist(OPT)), collapse = " ")))
  suppressWarnings(save_plots(df, out))
  cat(sprintf("\nmerged %d rows from %d of %d shard(s) into %s\n",
              nrow(df), length(parts), length(res), out))
  if ("node" %in% names(df)) {
    cat("\nnodes used (absolute times are only comparable within one):\n")
    print(table(df$node))
  }
  quit(save = "no")
}


## ---------------------------------------------------------------------
##  Build the problems locally, then shard them
## ---------------------------------------------------------------------

TIER <- BENCH_TIERS[[OPT$tier]]
if (is.null(TIER)) stop("unknown --tier '", OPT$tier, "'")

## Same rule as run-benchmarks.R: an explicit --tol wins, otherwise the tier
## decides. Without it the cluster run would sweep a different tolerance set
## than the identical local command and the two would not be comparable.
tol_name <- if ("tol" %in% SET) OPT$tol else TIER$tol
tolerances <- BENCH_TOLSETS[[tol_name]]
if (is.null(tolerances)) stop("unknown --tol '", tol_name, "'")
max_states <- as.integer(OPT$`max-states`)
max_sens   <- as.integer(OPT$`max-sens`)

cat(sprintf("building problems for tier '%s' ...\n", OPT$tier))
problems <- bench_problems_for_tier(OPT$tier, OPT$`petab-root`,
                                    conditions = OPT$conditions,
                                    max_states = max_states, max_sens = max_sens)
if (nzchar(OPT$models)) {
  pick <- strsplit(OPT$models, ",")[[1L]]
  problems <- problems[vapply(names(problems), function(n) any(startsWith(n, pick)), NA)]
}
if (!length(problems)) stop("no problems selected")

## Marks which models additionally get the pinned dense/sparse cells; the
## problem list itself is unchanged, so the shard balance below already
## sees the extra weight.
if (isTRUE(as.logical(OPT$`sparse-sweep`)))
  problems <- mark_sparse_sweep(problems,
                                max_density = as.numeric(OPT$`max-density`),
                                min_states  = as.integer(OPT$`min-sweep-states`))

rev_from <- as.integer(OPT$`reverse-from`)
modes    <- trimws(strsplit(OPT$modes, ",")[[1L]])
cov <- tier_coverage(problems, OPT$tier)
print_tier_coverage(cov, OPT$tier)

## "cell": one task per problem and mode, both solvers of a cell in that task, so
## the head-to-head ratio sees the same node load. Second order only up to
## --max-states-sens2 states, as run_all_problems() decides.
if (identical(OPT$split, "cell")) {
  cells <- expand.grid(mode = modes, name = names(problems), stringsAsFactors = FALSE)
  nst <- vapply(problems[cells$name], function(cs) cs[[1L]]$nstates, 0L)
  cells <- cells[cells$mode != "sens2" | nst <= as.integer(OPT$`max-states-sens2`), ]
  shards <- lapply(cells$name, function(nm) problems[nm])
  task_modes <- as.list(cells$mode)
  n_shards <- length(shards)
  OPT$shards <- as.character(n_shards)
  cat(sprintf("\n%d problems, %d cases -> %d task(s), one per problem and mode\n",
              length(problems), sum(lengths(problems)), n_shards))
} else if (identical(OPT$split, "shard")) {
  sh <- balance_shards(problems, n_shards, max_sens = max_sens, reverse_from = rev_from)
  shards <- sh$shards
  task_modes <- rep(list(modes), n_shards)
  cat(sprintf("\n%d problems, %d cases -> %d shard(s)\n",
              length(problems), sum(lengths(problems)), n_shards))
  print_shard_plan(shards, sh$load)
} else stop("--split is 'shard' or 'cell'")

sz <- format(utils::object.size(shards), units = "MB")
cat(sprintf("\nworkspace payload: %s\n", sz))
cat(sprintf("tolerances (%s): %s\n",
            if ("tol" %in% SET) "explicit --tol" else paste("from tier", OPT$tier),
            paste(sprintf("atol %.0e / rtol %.0e", tolerances$atol, tolerances$rtol),
                  collapse = "; ")))
cat(sprintf("equivalent local run:\n  Rscript benchmarks/run-benchmarks.R --tier %s --modes %s --cores %d\n",
            OPT$tier, OPT$modes, bench_cores))

## The job script: --jobscript as given, otherwise dMod2's Helix template with
## the partition line set to --partition, written to JOBDIR at submission.
if (nzchar(OPT$jobscript)) {
  if (!file.exists(OPT$jobscript)) stop("--jobscript ", OPT$jobscript, " does not exist")
  if ("partition" %in% SET)
    warning("--partition is ignored, the partition is the one in --jobscript",
            call. = FALSE, immediate. = TRUE)
  cat(sprintf("job script: %s\n", OPT$jobscript))
} else {
  helix <- system.file("slurm", "helix.sh", package = "dMod2")
  if (!nzchar(helix)) stop("this dMod2 has no slurm/helix.sh; update it or pass --jobscript")
  js <- readLines(helix, warn = FALSE)
  at <- grep("^#SBATCH --partition=", js)
  if (length(at) != 1L) stop(helix, " has no single #SBATCH --partition line")
  js[at] <- paste0("#SBATCH --partition=", OPT$partition)
  cat(sprintf("job script: dMod2's Helix template, %s\n", js[at]))
}

if (!tf(OPT$submit)) {
  cat("\nDry run, nothing submitted.\n")
  cat("Before submitting, verify on the cluster:\n",
      " 1. cppDE and dMod2 install and load for `module load math/R`\n",
      " 2. cppDE:::cvodeConfig$available is TRUE there (CVODE backend)\n",
      " 3. a C++ compiler is on PATH on the compute nodes, the benchmark\n",
      "    generates and compiles C++ at run time\n",
      " 4. $TMPDIR is node-local and writable; that is where models are built\n\n",
      "Then re-run with --machine user@host --submit\n", sep = "")
  quit(save = "no")
}


## ---------------------------------------------------------------------
##  Submit
## ---------------------------------------------------------------------

if (!nzchar(OPT$machine)) stop("--submit needs --machine user@host")

python   <- OPT$python
cfgs     <- solver_configs()
sweep_cfgs <- if (isTRUE(as.logical(OPT$`sparse-sweep`))) sparse_sweep_configs() else NULL
nrep     <- as.integer(OPT$nrep)
min_time <- as.numeric(OPT$`min-time`)
maxs2    <- as.integer(OPT$`max-sens2`)
maxs2fr  <- as.integer(OPT$`max-sens2-fr`)
maxst2   <- as.integer(OPT$`max-states-sens2`)
maxstff  <- as.integer(OPT$`max-states-ff`)

dir.create(JOBDIR, showWarnings = FALSE, recursive = TRUE)
jobscript <- OPT$jobscript
if (!nzchar(jobscript)) {
  jobscript <- file.path(JOBDIR, paste0(OPT$jobname, ".sh"))
  writeLines(js, jobscript)
}

cat(sprintf("\nsubmitting '%s' to %s with %s\n  %d cores allocated, %d workers, walltime %s\n",
            OPT$jobname, OPT$machine, jobscript, cores, bench_cores, OPT$walltime))

setwd(JOBDIR)
job <- dMod2::distributedComputing(
  {
    ## Runs on a compute node. `taskId` is this task's shard index and `cores` the
    ## allocation, of which --bench-cores run workers; the benchmark functions and
    ## `shards` arrive in the workspace.

    ## The workspace holds function objects, not attached packages, so cppDE has
    ## to be loaded here or every model fails and the shard returns nothing.
    if (nzchar(python)) Sys.setenv(RETICULATE_PYTHON = python)
    library(cppDE)
    stopifnot(isTRUE(cppDE:::cvodeConfig$available))
    Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
    builddir <- file.path(tempdir(), paste0("cppde_bench_", taskId))
    dir.create(builddir, showWarnings = FALSE, recursive = TRUE)

    ## Memory guards, before the fork so the workers inherit them. The Makevars goes
    ## under builddir, which is $TMPDIR and node-local: on a cluster with a shared
    ## home that is one file per task rather than every task fighting over one.
    bench_limit_compiler(max_compile_gb, dir = builddir)
    if (max_worker_gb > 0 && !isTRUE(bench_limit_process(max_worker_gb)))
      message("note: could not set a per-worker memory limit on ",
              Sys.info()[["nodename"]])

    out <- run_all_problems(shards[[taskId]], builddir = builddir,
                            tolerances = tolerances, modes = task_modes[[taskId]],
                            configs = cfgs, sweep_configs = sweep_cfgs,
                            nrep = nrep, cores = min(bench_cores, cores),
                            max_sens2 = maxs2, min_time = min_time,
                            compile_slots = compile_slots, max_sens = max_sens,
                            reverse_from = rev_from, max_states_sens2 = maxst2,
                            max_states_ff = maxstff, max_sens2_fr = maxs2fr)
    ## Stamp the hardware: absolute times are only comparable across rows
    ## that ran on the same node.
    if (!is.null(out) && nrow(out)) {
      out$shard <- taskId
      out$node  <- unname(Sys.info()[["nodename"]])
      out$cpu   <- tryCatch(sub(".*: ", "", grep("model name",
                     readLines("/proc/cpuinfo", warn = FALSE), value = TRUE)[1L]),
                     error = function(e) NA_character_)
    }
    out
  },
  tasks      = seq_len(n_shards),
  on         = dMod2::slurmCluster(OPT$machine, cores = cores, walltime = OPT$walltime,
                                   memPerCore = as.numeric(OPT$`mem-per-core`),
                                   jobscript = jobscript),
  jobname    = OPT$jobname,
  libs       = if (nzchar(OPT$libs)) strsplit(OPT$libs, ",")[[1L]] else NULL)

saveRDS(OPT[setdiff(names(OPT), c("dry-run", "submit", "collect", "help"))],
        file.path(JOBDIR, paste0(OPT$jobname, ".rds")))

print(job)
cat("\nsubmitted. Poll and fetch with:\n",
    sprintf("  Rscript benchmarks/run-on-cluster.R --collect --jobname %s\n",
            OPT$jobname), sep = "")
