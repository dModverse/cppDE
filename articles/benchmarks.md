# Benchmarks

The integrators of
[`cppODE()`](https://dmodverse.github.io/cppDE/reference/cppODE.md) are
compared with
[`cvode()`](https://dmodverse.github.io/cppDE/reference/cvode.md)
(SUNDIALS CVODES) on \\43\\ problems. In both backends, the right-hand
side, Jacobian, events and linear solver are derived from the same
expressions; the numerical cores differ. All results originate from one
saved run in
[`vignettes/articles/bench/`](https://github.com/dModverse/cppDE/tree/master/vignettes/articles/bench).

## Benchmark setup

- **Problems:** \\33\\ models of the PEtab benchmark collection
  [\[1\]](#ref-hass2019benchmark), [\[2\]](#ref-schmiester2021petab) and
  \\10\\ classical test problems.
- **Derivatives:** with respect to the estimated parameters in the ODE
  and estimated initial values, forward up to \\M = 32\\, reverse on
  Lang and Chen (\\M \ge 120\\).
- **Solver:** BDF/NDF with automatic choice of the linear solver at
  \\(\mathrm{rtol}, \mathrm{atol}) = (10^{-4}, 10^{-6})\\, \\(10^{-7},
  10^{-9})\\ and \\(10^{-10}, 10^{-12})\\.
- **Timing:** median of five batches of at least \\0.25\\ s on one core
  (AMD EPYC 7513). Ratios are geometric means over the tolerances and,
  where they summarize several problems, over the problems.
- **PEtab models:** a switch in time is an event with an
  undifferentiated switching time; no pre-equilibration.

| problem | \\n_x\\ | \\M\\ | problem | \\n_x\\ | \\M\\ | problem | \\n_x\\ | \\M\\ |
|:---|---:|---:|:---|---:|---:|:---|---:|---:|
| van der Pol† | 2 | 1 | Rahman 2016 | 7 | 9 | Bachmann 2011 | 25 | 27 |
| Bertozzi 2020 | 3 | 3 | Boehm 2014 | 8 | 6 | Isensee 2018 | 25 | 32 |
| Borghans 1997 | 3 | 20 | Elowitz 2000 | 8 | 18 | Lucarelli 2018 | 33 | 32 |
| OREGO† | 3 | 3 | HIRES† | 8 | 2 | Laske 2019 | 34 | 6 |
| Robertson† | 3 | 3 | Okuonghae 2020 | 8 | 14 | Alkan 2018 | 36 | 32 |
| Armistead 2024 | 4 | 10 | Weber 2015 | 8 | 26 | Brusselator, N = 24† | 48 | 3 |
| E5† | 4 | 3 | Brännmark 2010 | 9 | 14 | FitzHugh-Nagumo, N = 24† | 48 | 5 |
| Perelson 1996 | 4 | 2 | Fujita 2010 | 9 | 16 | Giordano 2020 | 51 | 32 |
| Zhao 2020 | 4 | 21 | Oliveira 2021 | 10 | 10 | Salazar-Cavazos 2020 | 75 | 6 |
| Beer 2014 | 5 | 6 | Schwen 2014 | 11 | 13 | Lang 2024 | 124 | 164 |
| Crauste 2017 | 5 | 12 | Raia 2011 | 14 | 18 | Brusselator, N = 64† | 128 | 3 |
| Fiedler 2016 | 6 | 12 | Zheng 2012 | 15 | 32 | FitzHugh-Nagumo, N = 64† | 128 | 5 |
| Sneyd 2002 | 6 | 14 | Blasi 2016 | 16 | 8 | Chen 2009 | 504 | 152 |
| Bruno 2016 | 7 | 7 | Pollution† | 20 | 25 |  |  |  |
| Liu 2025 | 7 | 7 | Raimúndez 2020 | 22 | 32 |  |  |  |

States \\n_x\\ and differentiated parameters \\M\\. PEtab models are
named by first author and year; † marks the classical test problems (van
der Pol at \\\mu = 1000\\, Brusselator and FitzHugh-Nagumo on \\N\\ grid
points). {.table}

## Comparison with CVODES

![Time ratio of the two backends, one marker per problem and mode; above
the line \`cppODE()\` is faster. A plain solve sits at the \$M\$ of the
sensitivity run of the same
problem.](benchmarks_files/figure-html/speedup-1.png)

Time ratio of the two backends, one marker per problem and mode; above
the line
[`cppODE()`](https://dmodverse.github.io/cppDE/reference/cppODE.md) is
faster. A plain solve sits at the \\M\\ of the sensitivity run of the
same problem.

| solve | problems | [`cppODE()`](https://dmodverse.github.io/cppDE/reference/cppODE.md) faster | mean ratio |
|:---|---:|---:|---:|
| without sensitivities | 43 | 39 | 1.13 |
| with sensitivities | 41 | 38 | 1.44 |
| \\M \le 3\\ | 9 | 7 | 1.24 |
| \\4 \le M \le 12\\ | 14 | 13 | 1.36 |
| \\13 \le M \le 32\\ | 18 | 18 | 1.63 |

- **Without sensitivities**, both backends require nearly the same
  number of steps (ratio \\1.03\\).
- **With sensitivities**, CVODES evaluates one Jacobian-vector product
  per parameter,
  [`cppODE()`](https://dmodverse.github.io/cppDE/reference/cppODE.md)
  one dual evaluation of \\f\\ with all \\M\\ tangents.
- [`cvode()`](https://dmodverse.github.io/cppDE/reference/cvode.md) is
  faster with sensitivities on Salazar-Cavazos and both Brusselators.

## Gradient cost

![Cost of one gradient by forward sensitivities in units of the plain
solve of the same problem and backend. The curves are linear in \$M\$,
fitted by least squares.](benchmarks_files/figure-html/gradient-1.png)

Cost of one gradient by forward sensitivities in units of the plain
solve of the same problem and backend. The curves are linear in \\M\\,
fitted by least squares.

The table lists the cost of one gradient in units of the plain solve:

| gradient | [`cppODE()`](https://dmodverse.github.io/cppDE/reference/cppODE.md) | [`cvode()`](https://dmodverse.github.io/cppDE/reference/cvode.md) |
|:---|:---|:---|
| forward sensitivities, fitted | \\1.4 + 0.52\\M\\ | \\1.2 + 0.78\\M\\ |
| adjoint, Lang (\\M = 164\\) | \\4.3\\ | \\29\\ |
| adjoint, Chen (\\M = 152\\) | \\3.6\\ | no result |

[`cppODE()`](https://dmodverse.github.io/cppDE/reference/cppODE.md) uses
the [discrete
adjoint](https://dmodverse.github.io/cppDE/articles/methods-reverse.md),
[`cvode()`](https://dmodverse.github.io/cppDE/reference/cvode.md) the
[CVODES
adjoint](https://dmodverse.github.io/cppDE/articles/methods-cvode.html#asa).

![Time of the CVODES adjoint over the time of the discrete adjoint, per
model and tolerance; right of the line the discrete adjoint is
faster.](benchmarks_files/figure-html/adjoint-1.png)

Time of the CVODES adjoint over the time of the discrete adjoint, per
model and tolerance; right of the line the discrete adjoint is faster.

The figure shows the models with \\M \ge 40\\ for which both adjoints
yield results. The discrete adjoint is \\7.5\\ to \\14.2\\ times faster
on Lang, Lucarelli and Raimúndez and \\1.3\\ to \\1.7\\ times on Zheng.
The discrete adjoint reuses the forward steps, whereas CVODES selects
new steps in the backward integration and recomputes the forward state
between checkpoints.

## Second-order derivatives

![Cost of one Hessian of the summed outputs in units of the plain solve.
The lines are power laws fitted over \$M \>
1\$.](benchmarks_files/figure-html/hessian-1.png)

Cost of one Hessian of the summed outputs in units of the plain solve.
The lines are power laws fitted over \\M \> 1\\.

Second-order derivatives are available in
[`cppODE()`](https://dmodverse.github.io/cppDE/reference/cppODE.md)
only. The runs cover models with \\n_x \le 30\\; forward over forward is
limited to models with up to \\10\\ states and \\10\\ parameters.

- The cost of [forward over
  reverse](https://dmodverse.github.io/cppDE/articles/methods-forward-reverse.md)
  increases approximately linearly in \\M\\, that of forward over
  forward quadratically.
- Forward over reverse is slower up to \\M = 3\\ and faster from \\M =
  6\\: by \\1.6\\ at \\M = 6\\ and by \\2.4\\ to \\8.6\\ at \\M = 9\\
  and \\10\\.
- Both modes attain the same accuracy: at \\\mathrm{rtol} = 10^{-10}\\
  the median deviation from the reference Hessian is \\9.4 \cdot
  10^{-10}\\ (forward over forward) and \\7.7 \cdot 10^{-10}\\ (forward
  over reverse).

## Sparse linear solver

![Time with the dense over time with the sparse linear solver, one
marker per model and backend; above the line sparse is
faster.](benchmarks_files/figure-html/sparse-1.png)

Time with the dense over time with the sparse linear solver, one marker
per model and backend; above the line sparse is faster.

Seventeen models were solved with both linear solvers. Up to \\n_x =
36\\, the choice has little effect on the solve time of
[`cppODE()`](https://dmodverse.github.io/cppDE/reference/cppODE.md)
(ratio \\0.94\\ to \\1.28\\). The sparse solver is faster by a factor of
\\1.5\\ to \\3.8\\ for \\n_x = 48\\ to \\128\\ and of \\8\\ at \\n_x =
504\\. The automatic choice selected the sparse solver for all of these
models.

## Accuracy against a reference

The error is defined as the largest deviation of a state from a
reference solution computed by CVODE (\\\mathrm{rtol} = 10^{-12}\\,
\\\mathrm{atol} = 10^{-14}\\), divided by the largest reference value of
the state. At equal tolerances the two backends are equally accurate:
the median error ratio
[`cppODE()`](https://dmodverse.github.io/cppDE/reference/cppODE.md)/[`cvode()`](https://dmodverse.github.io/cppDE/reference/cvode.md)
is \\1.00\\ without sensitivities and \\0.88\\ with.

![Scaled error against time per solve at the three tolerances, without
sensitivities, with \$n_x\$ in parentheses; down and to the left is
better. Sorted by \$n_x\$, the panels are the smallest, the largest and
evenly spaced problems in between: six of the PEtab models, three of the
classical stiff problems
(†).](benchmarks_files/figure-html/work-precision-1.png)

Scaled error against time per solve at the three tolerances, without
sensitivities, with \\n_x\\ in parentheses; down and to the left is
better. Sorted by \\n_x\\, the panels are the smallest, the largest and
evenly spaced problems in between: six of the PEtab models, three of the
classical stiff problems (†).

## Running the suite

``` sh
Rscript benchmarks/fetch-models.R
Rscript benchmarks/run-benchmarks.R --tier full --modes nosens,sens1,sens2
```

A run writes `results.csv` and the figures to
`benchmarks/results/<timestamp>/`. Tiers, options and cluster runs are
documented in the
[README](https://github.com/dModverse/cppDE/tree/master/benchmarks).

## References

\[1\]

H. Hass, C. Loos, E. Raimúndez-Álvarez, J. Timmer, J. Hasenauer, and C.
Kreutz, “Benchmark problems for dynamic modeling of intracellular
processes,” *Bioinformatics*, vol. 35, no. 17, pp. 3073–3082, 2019, doi:
[10.1093/bioinformatics/btz020](https://doi.org/10.1093/bioinformatics/btz020).

\[2\]

L. Schmiester *et al.*, “PEtab: Interoperable specification of parameter
estimation problems in systems biology,” *PLOS Computational Biology*,
vol. 17, no. 1, p. e1008646, 2021, doi:
[10.1371/journal.pcbi.1008646](https://doi.org/10.1371/journal.pcbi.1008646).
