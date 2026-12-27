# Steady states by pseudo-transient continuation

[`ptc()`](https://dmodverse.github.io/cppDE/reference/ptc.md) computes a
steady state by pseudo-transient continuation; `Pimpl()` of dMod2 uses
the same solver. Symbols follow the [notation
table](https://dmodverse.github.io/cppDE/articles/methods-overview.html#notation),
except that \\x\\ denotes the solved variables of a
[`cppFUN()`](https://dmodverse.github.io/cppDE/reference/cppFUN.md)
object and \\f(x, p)\\ the paired outputs.

## Steady-state problem

[`ptc()`](https://dmodverse.github.io/cppDE/reference/ptc.md) solves

\\G(x) = \begin{pmatrix} f(x, p) \\ C x - b \end{pmatrix} = 0 ,
\tag{1}\\

with \\C\\ the constraint matrix and \\b\\ the argument `total`. For a
reaction network the rows of \\C\\ are conserved quantities, and (1)
selects one root per value of \\b\\. With `flow = TRUE` (default), \\f\\
is the right-hand side of \\\dot x = f(x, p)\\ and the solver searches
for a stable steady state, not for an arbitrary root.

## Continuation step

With \\I_f\\ the identity on the rows of \\f\\ and zero on the rows of
\\C\\, every step solves

\\\left(\frac{I_f}{\Delta t} - \frac{\partial G}{\partial x}\right) d =
G(x) \tag{2}\\

for the step \\d\\ [\[1\]](#ref-kelley1998convergence),
[\[2\]](#ref-coffey2003pseudotransient). For small \\\Delta t\\, (2) is
an implicit Euler step of \\\dot x = f\\ on \\C x = b\\; for \\\Delta t
\to \infty\\ it is Newton’s method on (1). Far from the root, where
Newton’s method could jump to an unstable root or leave the positive
orthant, the iteration follows the flow; near the root, convergence is
quadratic.

- `positive = TRUE` (default): the update \\x_i \exp(d_i / x_i)\\, \\x +
  d\\ to first order, with the exponent capped at \\\pm\\`zmax`,
  projected back onto \\C x = b\\.
- `flow = FALSE`: the step follows the Newton flow, \\d = -(\partial
  G/\partial x)^{+} G \\ \Delta t / (1 + \Delta t)\\, to any regular
  root.

## Pseudo-time step control

The first step is \\\Delta t_0 = \mathrm{dtInit} / \max_i \|J\_{ii}\|\\
with `flow = TRUE` and \\\mathrm{dtInit}\\ otherwise. The local error of
an implicit Euler step is estimated as

\\e = \left(\frac{I_f}{\Delta t} - \frac{\partial G}{\partial
x}\right)^{-1} \begin{pmatrix} \tfrac12 \bigl(f(x + d, p) - f(x,
p)\bigr) \\ 0 \end{pmatrix} , \tag{3}\\

and measured in the root mean square of \\e_i /
(\mathrm{flowTol}\\\|x_i\| + \mathrm{abstol})\\. A step with error above
1 is repeated with a smaller \\\Delta t\\. After an accepted step,
\\\Delta t\\ grows with the reduction of the residual if the residual
has halved, otherwise by the error estimate. At large \\\Delta t\\, in
the Newton range, a step that halves the residual is accepted regardless
of the error. In the flow range the error is the only criterion, since
such a step can still leave the basin of the stable root.

## Convergence test

Row \\i\\ of (1) has converged when

\\\|G_i\| \le \mathrm{reltol} \sum_k \left\|\frac{\partial G_i}{\partial
x_k}\right\| \|x_k\| + \mathrm{abstol} \max_k \left\|\frac{\partial
G_i}{\partial x_k}\right\| , \tag{4}\\

a criterion that compares the residual with the turnover of the row, the
sum of the rates that cancel in this row. The test therefore scales with
the rates of the row. Contracting Newton steps then bring every variable
to within \\\mathrm{reltol}\\(\|x_i\| + \mathrm{abstol})\\ of the root.
Identical start values, parameters and controls yield the same root to
the last digit.

## Stability test

With \\N\\ an orthonormal kernel basis of \\C\\ from the singular value
decomposition, the flow on \\C x = b\\ near the root has the Jacobian

\\B = N^\mathsf{T} J N , \tag{5}\\

and the root is stable if every eigenvalue of \\B\\ has negative real
part. With `stability = TRUE` (default, `flow = TRUE` only),
[`ptc()`](https://dmodverse.github.io/cppDE/reference/ptc.md) accepts
the root while the leading eigenvalue satisfies \\\mathrm{Re}\\\lambda
\le \max(10^{-8} \max_k \|\lambda_k\|, \mathrm{stabilityTol})\\. A small
positive `stabilityTol` accepts a root from which perturbations depart
more slowly than on a time scale of interest, as near a Hopf
bifurcation.

From an unstable root \\x^\*\\, the search is restarted at \\x^\* \pm
\eta v\\, where \\v\\ is the real part of the leading eigenvector mapped
back by \\N\\. The side from which the iterates approached the root is
tried first. The factor \\\eta\\ is chosen such that every variable
changes by at most a tenth of the variable value. Near \\x^\*\\ the step
size is bounded so that the implicit Euler step departs along the
unstable direction, whereas Newton’s method would return to the root.
The new root is tested again; if neither side leads to a stable root,
[`ptc()`](https://dmodverse.github.io/cppDE/reference/ptc.md) reports
the unstable root, with the leading eigenvalue in `message`.

## References

\[1\]

C. T. Kelley and D. E. Keyes, “Convergence analysis of pseudo-transient
continuation,” *SIAM Journal on Numerical Analysis*, vol. 35, no. 2, pp.
508–523, 1998.

\[2\]

T. S. Coffey, C. T. Kelley, and D. E. Keyes, “Pseudotransient
continuation and differential-algebraic equations,” *SIAM Journal on
Scientific Computing*, vol. 25, no. 2, pp. 553–569, 2003.
