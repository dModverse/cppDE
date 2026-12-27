# Grid and refinement of the sweep

The reverse mode of
[`cppODE()`](https://dmodverse.github.io/cppDE/reference/cppODE.md)
differentiates on the value-run grid. Where this grid does not resolve
the linearized flow, `refine` enforces the tolerances in the sweep.
Symbols follow the [notation
table](https://dmodverse.github.io/cppDE/articles/methods-overview.html#notation).
The R interface consists of
[`adjointControl()`](https://dmodverse.github.io/cppDE/reference/adjointControl.md)
(`refine`, `gradtol`, `trace`), passed as `adjoint` to
[`solveODE()`](https://dmodverse.github.io/cppDE/reference/solveODE.md),
and `sensErrCon`.

## Internal numerical differentiation

In Bock’s internal numerical differentiation
[\[1\]](#ref-bock1981numerical), [\[2\]](#ref-albersmeyer2010adjoint)
the nominal run is fully adaptive, and the selected step sizes are
treated as constants of the differentiated scheme. For the result
\\y_h(\theta)\\ on the grid selected at \\\theta\\, \\ \frac{\mathrm{d}
y\_{h}}{\mathrm{d}\theta} = \frac{\partial y\_{h}}{\partial \theta} +
\sum\_{k} \frac{\partial y\_{h}}{\partial h\_{k}}\\ \frac{\mathrm{d}
h\_{k}}{\mathrm{d}\theta} , \tag{1} \\ this approach computes the first
term. The grid effect, given by the sum, is \\O(\mathrm{tol})\\ and is
omitted. Computing it by differentiation of the control law makes the
discrete adjoint inconsistent with the adjoint ODE
[\[3\]](#ref-eberhard1999automatic), [\[4\]](#ref-alexe2009discrete) and
does not capture the jumps of the grid where an accepted step becomes a
rejected one.

## Grids of the forward and reverse modes

Each mode returns the state it integrated and the derivative of the
scheme that produced it.

| mode | grid |
|:---|:---|
| forward, `sensErrCon = TRUE` (default) | error norm over state and sensitivities, [Forward (4)](https://dmodverse.github.io/cppDE/articles/methods-forward.html#eq-wrms-sens): finer, the values differ from a value run by \\O(\mathrm{tol})\\ |
| forward, `sensErrCon = FALSE` | that of a value run, up to rounding |
| reverse | that of a value run |

## Unresolved linearized flow

The step-map derivative is accurate where the step resolves the flow on
the tangent modes, while the error test of a value run measures only the
state. On a trajectory at rest (an undriven state at zero, a steady
state) the error estimate is zero, the step grows by the maximum
controller factor, and the adjoint is the exact derivative of a scheme
far from the flow. For \\\dot x = -k x\\, \\\dot y = k x - y\\ from \\x
= y = 0\\ with outputs at \\0, 1, \ldots, 50\\, the `bdf` value pass
requires three steps and the derivative of \\\sum_o y(t_o)\\ in \\y(0)\\
is \\4.84\\; the derivative of the flow, returned by `refine`, is
\\1.58\\. Internal numerical differentiation fails in the same way for
\\\dot x = p x\\ from \\x = 0\\ [\[2, Sec.
6.7.5\]](#ref-albersmeyer2010adjoint), as does forward automatic
differentiation through an adaptive solver whose controller norm omits
the derivative parts [\[5\]](#ref-sapienza2024differentiable).

The following related cases are resolved by [refining the
sweep](#refine), not by the value pass:

- a state that is small compared with
  \\\mathtt{abstol}/\mathtt{reltol}\\;
- a parameter whose influence is not visible in the state: in \\\dot x =
  -k x + \sin(100 t)\\ u\\ at \\u = 0\\ the state is smooth while
  \\\partial x/\partial u\\ follows the fast forcing;
- a parameter entering only through an event value, which affects the
  flow from that event onward.

## Refining the sweep

`adjointControl(refine = TRUE)` enforces the tolerances in each step of
the sweep, on the stored trajectory. The local error test is that of the
CVODES backward problem [\[6\]](#ref-serban2005cvodes), so that a
tolerance has the same meaning in both. Step \\n\\ propagates
\\\lambda(t_n)\\ backwards and adds \\\Delta\bar\theta_n\\ to the
running gradient \\\bar\theta(t_n)\\, the sum from the end of the run
down to \\t_n\\. With \\\delta\\ the error estimate of the step adjoint,
the step is accepted when \\ \begin{gathered}
\max\Bigl(\bigl\\\delta\lambda(t_n)\bigr\\\_{\mathrm{rms},\\w\_\lambda},\\
\bigl\\\delta\Delta\bar\theta_n\bigr\\\_{\mathrm{rms},\\w\_\theta}\Bigr)
\le 1, \\ w\_{\lambda,i} = \mathtt{reltol}\\\|\lambda_i(t_n)\| +
\mathtt{abstol}, \qquad w\_{\theta,i} =
\mathtt{reltol}\\\|\bar\theta_i(t_n)\| + \mathtt{gradtol},
\end{gathered} \tag{2} \\ in the norm of [Stepping
(8)](https://dmodverse.github.io/cppDE/articles/methods-stepping.html#eq-wrms).
The gradient term is included only with `gradtol`, an absolute
tolerance, corresponding to the error control of the quadrature in
CVODES (`CVodeSetQuadErrConB`). The test is local: step errors
accumulate over the sweep.

**One-step methods.** A step failing [(2)](#eq-refine-test) is repeated
from the start state in \\m = 2, 4, \ldots\\ substeps, forward and
backward, with the error estimated from successive refinements. `rb4`
has an embedded adjoint, so that a step that already satisfies the test
is retained; `tsit5` has no embedded adjoint and starts with the
halving.

**Multistep methods.** The Nordsieck array couples a step to the
history, so that substeps would alter the input of every later step. The
refined sweep instead integrates the flow adjoint over each grid
interval from the stored start state and passes only the state cotangent
across grid points. The flow over an interval of length \\H\\ is
approximated by the extrapolated linearly implicit Euler method, the
scheme of SEULEX [\[7, Sec. IV.9\]](#ref-hairer2010solving): chain \\j\\
takes \\j\\ steps of \\h_j = H/j\\, \\ \bigl(h_j^{-1} I - J_0\bigr)\\
D_k = f(x_k, t_k), \qquad x\_{k+1} = x_k + D_k, \tag{3} \\ with \\J_0\\
a Jacobian constant over the interval, and the Aitken-Neville
extrapolation of the chain adjoints raises the order by one per chain
until the interval satisfies [(2)](#eq-refine-test). An interval that
fails is halved.

`adjointControl(trace = TRUE)` reports the substeps of every step in
`$adjoint$substeps`. The number of halvings is limited. For an error
source that the refinement does not reduce, such as a forcing far faster
than the steps, the estimate underestimates the error.

## Value correction of the refined sweep

The refined sweep replaces each step or interval by the map whose
adjoint passed the test, linearized at the stored states. With the
observation seeds \\w_o\\ it differentiates the linear functional
\\\sum_o w_o^{\mathsf T} x(t_o)\\, whose first-order change equals that
of a nonlinear \\\mathcal{J}\\ with \\w_o = \partial
\mathcal{J}/\partial x(t_o)\\. A refined solve returns this change per
seed column as `$correction`, \\ C = \sum_n
\Bigl\[\lambda\_{n+1}^{\mathsf T}\bigl(\tilde\Phi_n(x^h_n) -
x^h\_{n+1}\bigr) + \sum\_{t_o \in (t_n, t\_{n+1}\]} w_o^{\mathsf
T}\bigl(\tilde x(t_o) - y_o\bigr)\Bigr\], \tag{4} \\ with \\x^h_n\\ the
stored states, \\\tilde\Phi_n\\ the accepted map of step \\n\\,
\\\lambda\_{n+1}\\ the cotangent received from the subsequent step,
\\y_o\\ the value returned at \\t_o\\, and \\\tilde x(t_o)\\ the value
of the accepted map at this time. The sum of the value and \\C\\ equals
the functional of the differentiated trajectory up to terms quadratic in
the defects; for a linear model it equals \\x_0^{\mathsf T}\bar x_0\\ up
to rounding.

The corrected value is the value of the function whose gradient is
returned. It is not necessarily closer to the exact objective. If every
step is substepped, the correction shifts a coarse value toward the
converged one; at tight tolerances on smooth problems it can shift the
value away by \\O(\mathrm{tol})\\.

## References

\[1\]

H. G. Bock, “Numerical treatment of inverse problems in chemical
reaction kinetics,” in *Modelling of chemical reaction systems*, vol.
18, K. H. Ebert, P. Deuflhard, and W. Jäger, Eds., in Springer series in
chemical physics, vol. 18., Berlin, Heidelberg: Springer, 1981, pp.
102–125. doi:
[10.1007/978-3-642-68220-9_8](https://doi.org/10.1007/978-3-642-68220-9_8).

\[2\]

J. Albersmeyer, “Adjoint-based algorithms and numerical methods for
sensitivity generation and optimization of large scale dynamic systems,”
PhD thesis, Ruprecht-Karls-Universität Heidelberg, 2010. Available:
<https://archiv.ub.uni-heidelberg.de/volltextserver/11651/>

\[3\]

P. Eberhard and C. Bischof, “Automatic differentiation of numerical
integration algorithms,” *Mathematics of Computation*, vol. 68, no. 226,
pp. 717–732, 1999, doi:
[10.1090/S0025-5718-99-01027-3](https://doi.org/10.1090/S0025-5718-99-01027-3).

\[4\]

M. Alexe and A. Sandu, “On the discrete adjoints of adaptive time
stepping algorithms,” *Journal of Computational and Applied
Mathematics*, vol. 233, no. 4, pp. 1005–1020, 2009, doi:
[10.1016/j.cam.2009.08.109](https://doi.org/10.1016/j.cam.2009.08.109).

\[5\]

F. Sapienza *et al.*, “Differentiable programming for differential
equations: A review.” \[Online\]. Available:
<https://arxiv.org/abs/2406.09699>

\[6\]

R. Serban and A. C. Hindmarsh, “CVODES: The sensitivity-enabled ODE
solver in SUNDIALS,” in *Proceedings of IDETC/CIE 2005, volume 6: 5th
international conference on multibody systems, nonlinear dynamics, and
control*, Long Beach, CA: ASME, 2005, pp. 257–269. doi:
[10.1115/DETC2005-85597](https://doi.org/10.1115/DETC2005-85597).

\[7\]

E. Hairer and G. Wanner, *Solving ordinary differential equations II:
Stiff and differential-algebraic problems*, 2nd ed. in Springer series
in computational mathematics, no. 14. Springer, 1996. doi:
[10.1007/978-3-642-05221-7](https://doi.org/10.1007/978-3-642-05221-7).
