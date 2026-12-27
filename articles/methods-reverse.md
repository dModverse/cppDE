# Reverse mode: the discrete adjoint

The reverse mode of
[`cppODE()`](https://dmodverse.github.io/cppDE/reference/cppODE.md)
returns a gradient at a cost independent of the number of parameters, as
the discrete adjoint of the computed trajectory;
[`cvode()`](https://dmodverse.github.io/cppDE/reference/cvode.md)
computes the continuous adjoint. Symbols follow the [notation
table](https://dmodverse.github.io/cppDE/articles/methods-overview.html#notation).
The R interface consists of `derivMode = "reverse"` of
[`cppODE()`](https://dmodverse.github.io/cppDE/reference/cppODE.md), the
arguments `cotangent`, `keepStore`, `store` and `adjoint` of
[`solveODE()`](https://dmodverse.github.io/cppDE/reference/solveODE.md),
and
[`adjointControl()`](https://dmodverse.github.io/cppDE/reference/adjointControl.md)
and
[`releaseStore()`](https://dmodverse.github.io/cppDE/reference/releaseStore.md).

## Gradient of one objective

Parameter estimation requires the gradient of a scalar objective
function \\\mathcal{J}(\theta)\\, such as a likelihood or a residual sum
of squares, with respect to all \\M\\ parameters \\\theta\\. With
[forward
sensitivities](https://dmodverse.github.io/cppDE/articles/methods-forward.md),
one tangent per parameter, the cost is about \\M\\ solves. The reverse
mode requires one forward solve and one backward sweep, independent of
\\M\\ [\[1\]](#ref-griewank2008evaluating),
[\[2\]](#ref-naumann2012art). With the solver steps \\\theta \to x_1 \to
\dots \to x_N\\, the gradient is the product of the Jacobians, \\
\frac{\mathrm{d}\mathcal{J}}{\mathrm{d}\theta} = \frac{\partial
\mathcal{J}}{\partial x_N}\\ \frac{\partial x_N}{\partial x\_{N-1}}
\cdots \frac{\partial x_2}{\partial x_1}\\ \frac{\partial x_1}{\partial
\theta} . \\ The forward mode evaluates this product from the right,
through the \\n_x \times M\\ sensitivities, and the reverse mode from
the left, through rows of length \\n_x\\, the *adjoint* \\\lambda\\. The
factors depend on the states, so that the forward solve stores the data
required by the backward sweep.

A reverse solve returns a contraction: for a cotangent \\w \in
\mathbb{R}^{n\_{\mathrm{obs}} \times n_x}\\ on the observed trajectory,
one sweep computes \\ \bar\theta_j = \sum\_{o=1}^{n\_{\mathrm{obs}}}
\sum\_{i=1}^{n_x} w\_{oi} \\ \frac{\partial x_i(t_o)}{\partial
\theta_j}, \qquad j = 1,\dots,M, \tag{1} \\ with \\\theta = (x_0, p)\\,
\\M = n_x + n_p\\, and \\w_o \in \mathbb{R}^{n_x}\\ the row of \\w\\ at
\\t_o\\. For \\w\_{oi} = \partial \mathcal{J}/\partial x_i(t_o)\\ (for
least squares, the weighted residual), \\\bar\theta = \nabla\_\theta
\mathcal{J}\\. Several cotangents, passed as columns of a
three-dimensional array, require one sweep each.

### Example: two Euler steps

For \\\dot x = -k x\\, two explicit Euler steps of size \\h\\ and
\\\mathcal{J} = x_2\\, each step multiplies the state by \\a = 1 - hk\\:
\\ x_1 = a\\x_0, \qquad x_2 = a\\x_1, \qquad \mathcal{J} = x_2 = a^2 x_0
. \\ A step has the derivatives \\\partial x\_{n+1}/\partial k =
-h\\x_n\\ and \\\partial x\_{n+1}/\partial x_n = a\\.

*Forward.* The tangent \\s_n = \mathrm{d}x_n/\mathrm{d}k\\ starts at
\\s_0 = 0\\: \\ s_1 = a\\s_0 - h\\x_0 = -h\\x_0, \qquad s_2 = a\\s_1 -
h\\x_1 = -2h\\a\\x_0 . \\ The derivative in \\x_0\\ requires a second
tangent, initialized with \\1\\.

*Reverse.* The adjoint \\\lambda_n = \partial \mathcal{J}/\partial x_n\\
starts at \\\lambda_2 = 1\\. Each transposed step passes
\\a\lambda\_{n+1}\\ to the previous state and adds
\\-h\\x_n\lambda\_{n+1}\\ to the parameter cotangent \\\bar k\\: \\
\lambda_1 = a\\\lambda_2 = a, \qquad \bar k = -h\\x_1\lambda_2 =
-h\\a\\x_0, \\ \\ \lambda_0 = a\\\lambda_1 = a^2, \qquad \bar k =
-h\\a\\x_0 - h\\x_0\lambda_1 = -2h\\a\\x_0 . \\ One backward pass yields
both derivatives and uses the stored \\x_1\\ and \\x_0\\. A further
parameter adds a tangent in the forward mode and one entry of
\\\bar\theta\\ in the reverse mode.

\\-2h(1-hk)\\x_0\\ is the exact derivative of the computed
\\\mathcal{J}\_h = (1-hk)^2 x_0\\, not of the exact solution \\x(2h) =
e^{-2hk}x_0\\, whose derivative is \\-2h\\e^{-2hk}x_0\\. At \\h = 0.5\\,
\\k = 1\\, \\x_0 = 1\\, the computed value is \\\mathcal{J}\_h = 0.25\\
with derivative \\-0.5\\, whereas the exact value is \\0.368\\ with
derivative \\-0.368\\ ([Discrete and continuous
adjoints](#discrete-and-continuous-adjoints)).

## Adjoint equation

The time-continuous form evaluates [(1)](#eq-adjoint-contraction)
without the sensitivity \\S_p\\ of [Forward
(1)](https://dmodverse.github.io/cppDE/articles/methods-forward.html#eq-sensitivity-p).
The adjoint \\\lambda(t) \in \mathbb{R}^{n_x}\\ is integrated backwards
from the end of the observed interval, \\ \dot\lambda = -J(x, p,
t)^{\mathsf T}\lambda, \qquad \lambda(T^+) = 0, \qquad \lambda(t_o^-) =
\lambda(t_o^+) + w_o, \tag{2} \\ the counterpart of \\\lambda_n =
a\\\lambda\_{n+1}\\. Along the solution the Jacobian terms cancel, \\
\frac{\mathrm{d}}{\mathrm{d}t} \left(\lambda^{\mathsf T} S_p\right) =
-\lambda^{\mathsf T} J S_p + \lambda^{\mathsf T}\\ \left(J S_p +
\frac{\partial f}{\partial p}\right) = \lambda^{\mathsf T}
\frac{\partial f}{\partial p}, \tag{3} \\ so \\\lambda\\ does not depend
on the choice of \\\theta\\. Integration of [(3)](#eq-adjoint-identity)
over \\\[t_0, T\]\\, where the jumps contribute the terms of
[(1)](#eq-adjoint-contraction), yields \\ \bar\theta =
\left(\frac{\partial x_0}{\partial \theta}\right)^{\\\mathsf T}\\
\lambda(t_0) + \left(\frac{\partial p}{\partial
\theta}\right)^{\\\mathsf T}\\ \int\_{t_0}^{T} \left(\frac{\partial
f}{\partial p}\right)^{\\\mathsf T}\\\lambda(t)\\ \mathrm{d}t . \tag{4}
\\ For \\\theta = (x_0, p)\\ the outer factors are identities, and a
reverse solve reports \\ \bar x_0 = \lambda(t_0), \qquad \bar p =
\int\_{t_0}^{T} \left(\frac{\partial f}{\partial p}\right)^{\\\mathsf
T}\\\lambda(t)\\ \mathrm{d}t, \tag{5} \\ the counterparts of
\\\lambda_0\\ and \\\bar k\\, stacked in the row order of the `tangent`
argument, states first. A reparameterization \\(x_0, p) = \Phi(\theta)\\
enters afterwards through the outer factors of
[(4)](#eq-adjoint-result), the chain rule of [Forward
(2)](https://dmodverse.github.io/cppDE/articles/methods-forward.html#eq-sensitivity-theta)
applied on the left. The cost is one backward solve of dimension \\n_x\\
and a quadrature of dimension \\n_p\\, independent of \\M\\.

## Discrete adjoint in cppODE()

`cppODE(..., derivMode = "reverse")` does not integrate
[(2)](#eq-adjoint-ode). As in the Euler example, the forward run stores
one checkpoint per accepted step, without derivatives, so that the
memory requirement is linear in the number of steps. The backward sweep
applies the transposed accepted steps, last to first, and accumulates
the parameter part of [(5)](#eq-adjoint-quadrature). Step sizes are
constants of the differentiated map ([Internal numerical
differentiation](https://dmodverse.github.io/cppDE/articles/methods-reverse-checks.html#ind)).

### Adjoint of the step map

A multistep step maps the Nordsieck array \\z\\ through predictor,
corrector and update, \\ z^{\text{pred}} = A\\ z^{\text{in}}, \qquad
r\bigl(\Delta, z^{\text{pred}}, \theta\bigr) = 0, \qquad z^{\text{out}}
= B\\ z^{\text{pred}} + c\\ \Delta, \tag{6} \\ with the correction
\\\Delta\\ and the residual \\r(\Delta, z, \theta) = f(z_0 + \Delta,
t\_{n+1}, \theta) - (\ell z_1 + \Delta)/\gamma\\ of [Stepping
(3)-(4)](https://dmodverse.github.io/cppDE/articles/methods-stepping.html#eq-newton).
\\A\\, \\B\\ and \\c\\ act on the slots of \\z\\, equally for every
state. The transposes of \\A\\ and \\B\\ follow directly. The transposed
corrector maps the cotangent \\\bar\Delta\\ of the correction to
\\\mu\\, \\ \bigl(I/\gamma - J(y)\bigr)^{\mathsf T} \mu = \bar\Delta,
\qquad y = z_0^{\text{pred}} + \Delta , \tag{7} \\ and passes
\\J(y)^{\mathsf T}\mu\\ to \\z_0^{\text{pred}}\\,
\\-(\ell/\gamma)\\\mu\\ to \\z_1^{\text{pred}}\\ and \\(\partial
f/\partial\theta)(y)^{\mathsf T}\mu\\ to \\\bar\theta\\.

| method | transposed step |
|:---|:---|
| `bdf` | the corrector equation, [(7)](#eq-step-adjoint) solved to a tenth of the tolerance on \\\lambda\\ |
| `adams` | the corrector iterations of the forward run, one by one, with the iteration matrix used there |
| `rb4` | the stage recursion, six solves with one factorization |
| `tsit5` | the backward recursion over the tableau |

Under `bdf`, the tangent of \\\Delta\\ can remain unconverged after the
iterations of the forward run although \\\Delta\\ has converged. The
sweep therefore solves the corrector equation instead. Under `adams`,
the iterations themselves are differentiated, since the exactly solved
step can be unstable on a stiff model at step sizes where the performed
iterations are not. The forward sensitivities with `sensErrCon = FALSE`
undergo the iterations of the values under both methods ([Forward
sensitivities](https://dmodverse.github.io/cppDE/articles/methods-forward.html#corrector)).

The sweep reads only the checkpoints, so that value run and sweep can be
separate calls. A gradient requires this separation, since the cotangent
is computed from the values ([Gradient of an
objective](https://dmodverse.github.io/cppDE/articles/guide-reverse.html#gradient-of-an-objective)).
The reverse mode supports all four methods, time- and root-triggered
events ([Events in reverse
mode](https://dmodverse.github.io/cppDE/articles/methods-reverse-events.md)),
forcings, batches and the sparse linear solver.

## Discrete and continuous adjoints

The discrete adjoint of
[`cppODE()`](https://dmodverse.github.io/cppDE/reference/cppODE.md)
discretizes, then differentiates: it is the derivative of the steps
performed by the forward solver. The continuous adjoint of
[`cvode()`](https://dmodverse.github.io/cppDE/reference/cvode.md), the
adjoint sensitivity analysis (ASA) of CVODES, differentiates, then
discretizes: a second integrator with separate step-size control solves
[(2)](#eq-adjoint-ode) and [(5)](#eq-adjoint-quadrature) backwards over
forward states interpolated between checkpoints
[\[3\]](#ref-cao2003adjoint) ([cvode() and the CVODES
adjoint](https://dmodverse.github.io/cppDE/articles/methods-cvode.html#asa)).

With \\\mathcal{J}\\ the objective of the exact solution and
\\\mathcal{J}\_h\\ that of the computed one, the discrete adjoint is
\\\nabla\_\theta \mathcal{J}\_h\\ on the value-run grid. Under `adams`,
`rb4` and `tsit5`, \\\mathcal{J}\_h\\ is the value returned by the
solver. Under `bdf`, it is the value with the corrector equations
solved, with which the returned value agrees to within the corrector
test. The continuous adjoint approximates \\\nabla\_\theta \mathcal{J}\\
up to the discretization error of both solves and differs from
\\\nabla\_\theta \mathcal{J}\_h\\ by \\O(\mathrm{tol})\\; in the Euler
example it would approximate \\-0.368\\, not \\-0.5\\.

|  | discrete adjoint | continuous adjoint |
|:---|:---|:---|
| call | `cppODE(..., derivMode = "reverse")` | `cvode(..., derivMode = "reverse")` |
| backward pass | transposed steps, forward grid | second integrator for [(2)](#eq-adjoint-ode) |
| forward states | checkpoint per step | checkpoint every `asaCheckpoints` steps, interpolated |
| event | transposed jump arithmetic | restart with transposed saltation |
| consistent with value | up to rounding, `bdf` to the corrector test | to \\O(\mathrm{tol})\\ |

The two adjoints. Both converge to \\\nabla\_\theta \mathcal{J}\\ as the
tolerance is lowered. {.table}

**Consistency with the value.** Line searches, trust-region ratios and
gradient stopping tests assume that the gradient is the derivative of
the value. Near the optimum \\\nabla\_\theta \mathcal{J}\\ decreases to
the magnitude of an \\O(\mathrm{tol})\\ error, and an inconsistent
gradient can yield a direction in which the computed value does not
decrease. The discrete adjoint is the gradient of the value supplied to
the optimizer, under `bdf` up to the corrector test.

**Refined sweep.** Where the value grid is too coarse for the
derivative, such as for a trajectory at rest integrated in a few steps,
`adjointControl(refine = TRUE)` enforces the tolerances in the sweep and
differentiates the solution map of the ODE instead of the step map
([Grid and refinement of the
sweep](https://dmodverse.github.io/cppDE/articles/methods-reverse-checks.html#state-error)).

## Example: Michaelis-Menten conversion

\\x\\ is converted into \\y\\ by Michaelis-Menten kinetics. \\y\\ is
degraded with first-order kinetics and observed at eleven time points.
The objective function is \\\mathcal{J} = \sum_o \bigl(y(t_o) -
d_o\bigr)^2\\. The cotangent \\w_o\\ contains \\2\bigl(y(t_o) -
d_o\bigr)\\ in the column of \\y\\.

``` r

library(cppDE)
eqns  <- c(x = "-k1*x/(Km + x)", y = "k1*x/(Km + x) - k2*y")
parms <- c(x = 2, y = 0, k1 = 1, Km = 0.5, k2 = 0.3)
times <- 0:10
data  <- c(0, 0.7, 1.1, 1.2, 1.15, 1.05, 0.9, 0.8, 0.7, 0.6, 0.5)

methods <- c("bdf", "rb4")
fwd <- lapply(setNames(nm = methods), function(m)
  cppODE(eqns, method = m, modelname = paste0("mmFwd_", m), compile = FALSE))
rev <- lapply(setNames(nm = methods), function(m)
  cppODE(eqns, method = m, derivMode = "reverse",
         modelname = paste0("mmRev_", m), compile = FALSE))
do.call(compile, c(unname(c(fwd, rev)), list(output = "mmNative")))

hasCvode <- codegenAvailable("cvode")
if (hasCvode) {
  asa <- cvode(eqns, derivMode = "reverse", modelname = "mmAsa", compile = FALSE)
  compile(asa, output = "mmCvode")
}
```

The CVODES adjoint does not keep a store. The value run is therefore
performed with a zero cotangent.

``` r

cotangent <- function(y) {
  w <- matrix(0, length(times), 2, dimnames = list(NULL, c("x", "y")))
  w[, "y"] <- 2 * (y - data)
  w
}
gradForward <- function(tol, method = "bdf", sensErrCon = FALSE) {
  out <- solveODE(fwd[[method]], times, parms, abstol = tol, reltol = tol,
                  sensErrCon = sensErrCon)
  2 * colSums((out$variable[, "y"] - data) * out$tangent[, "y", ])
}
gradReverse <- function(tol, method = "bdf") {
  val <- solveODE(rev[[method]], times, parms, abstol = tol, reltol = tol,
                  keepStore = TRUE)
  solveODE(rev[[method]], times, parms, abstol = tol, reltol = tol,
           store = val$store, cotangent = cotangent(val$variable[, "y"]))$cotangent[, 1]
}
gradAsa <- function(tol) {
  if (!hasCvode) return(rep(NA_real_, length(parms)))
  val <- solveODE(asa, times, parms, abstol = tol, reltol = tol,
                  cotangent = cotangent(0 * data))
  solveODE(asa, times, parms, abstol = tol, reltol = tol,
           cotangent = cotangent(val$variable[, "y"]))$cotangent[, 1]
}

exact <- gradForward(1e-12, "rb4", sensErrCon = TRUE)
exact
#>          x          y         k1         Km         k2 
#> -1.4861036 -0.8366524  0.7868458 -0.5163659  9.5726795
```

A forward solve at `reltol = 1e-12` serves as the reference for
\\\nabla\_\theta \mathcal{J}\\. The tables list the largest difference
over the five entries, relative to the largest entry.

``` r

gap <- function(a, b) max(abs(a - b)) / max(abs(b))
tols <- 10^-(4:10)
gapTable <- function(method) {
  t(sapply(tols, function(tol) {
    forward <- gradForward(tol, method)
    discrete <- gradReverse(tol, method)
    c(reltol = tol,
      "discrete vs forward" = gap(discrete, forward),
      "discrete vs exact" = gap(discrete, exact),
      "continuous vs exact" = gap(gradAsa(tol), exact))
  }))
}
knitr::kable(formatC(gapTable("bdf"), format = "e", digits = 1), align = "r",
             caption = "bdf")
```

|  reltol | discrete vs forward | discrete vs exact | continuous vs exact |
|--------:|--------------------:|------------------:|--------------------:|
| 1.0e-04 |             1.3e-04 |           3.1e-03 |             2.0e-03 |
| 1.0e-05 |             1.0e-05 |           5.0e-04 |             9.0e-05 |
| 1.0e-06 |             1.4e-06 |           6.5e-05 |             5.0e-06 |
| 1.0e-07 |             8.7e-08 |           3.2e-06 |             1.6e-06 |
| 1.0e-08 |             3.0e-08 |           5.4e-08 |             6.0e-08 |
| 1.0e-09 |             6.0e-10 |           5.2e-09 |             4.5e-09 |
| 1.0e-10 |             9.6e-11 |           1.9e-09 |             8.4e-10 |

bdf {.table}

``` r

knitr::kable(formatC(gapTable("rb4"), format = "e", digits = 1), align = "r",
             caption = "rb4")
```

|  reltol | discrete vs forward | discrete vs exact | continuous vs exact |
|--------:|--------------------:|------------------:|--------------------:|
| 1.0e-04 |             1.9e-16 |           1.1e-05 |             2.0e-03 |
| 1.0e-05 |             5.6e-16 |           2.2e-06 |             9.0e-05 |
| 1.0e-06 |             9.3e-16 |           8.2e-08 |             5.0e-06 |
| 1.0e-07 |             1.7e-15 |           2.1e-08 |             1.6e-06 |
| 1.0e-08 |             4.4e-16 |           2.9e-09 |             6.0e-08 |
| 1.0e-09 |             4.6e-15 |           1.1e-10 |             4.5e-09 |
| 1.0e-10 |             8.2e-15 |           4.2e-11 |             8.4e-10 |

rb4 {.table}

Under `rb4` the discrete adjoint agrees with the forward sensitivities
on the value-run grid up to rounding, since both are \\\nabla\_\theta
\mathcal{J}\_h\\. Under `bdf` the two differ by the error remaining
after the corrector iterations of the forward run, which decreases with
the tolerance.

The
[guide](https://dmodverse.github.io/cppDE/articles/guide-reverse.html#choice-of-derivative-mode)
lists the appropriate derivative mode for each application. The dMod2
article on trust-region optimization compares [Gauss-Newton with forward
derivatives against SR1 with reverse
derivatives](https://dmodverse.github.io/dMod2/articles/methods-trust.html#forward-and-reverse-derivatives-on-the-oppelt-fit)
on a real objective.

## References

\[1\]

A. Griewank and A. Walther, *Evaluating derivatives: Principles and
techniques of algorithmic differentiation*, 2nd ed. in Other titles in
applied mathematics, no. 105. SIAM, 2008. doi:
[10.1137/1.9780898717761](https://doi.org/10.1137/1.9780898717761).

\[2\]

U. Naumann, *The art of differentiating computer programs: An
introduction to algorithmic differentiation*. in Software, environments,
and tools, no. 24. SIAM, 2012. doi:
[10.1137/1.9781611972078](https://doi.org/10.1137/1.9781611972078).

\[3\]

Y. Cao, S. Li, L. Petzold, and R. Serban, “Adjoint sensitivity analysis
for differential-algebraic equations: The adjoint DAE system and its
numerical solution,” *SIAM Journal on Scientific Computing*, vol. 24,
no. 3, pp. 1076–1089, 2003, doi:
[10.1137/S1064827501380630](https://doi.org/10.1137/S1064827501380630).
