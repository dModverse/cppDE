# cvode() and the CVODES adjoint

[`cvode()`](https://dmodverse.github.io/cppDE/reference/cvode.md)
provides SUNDIALS CVODES, the established implementation of BDF and
Adams methods with forward and adjoint sensitivities, through the
[`solveODE()`](https://dmodverse.github.io/cppDE/reference/solveODE.md)
interface of
[`cppODE()`](https://dmodverse.github.io/cppDE/reference/cppODE.md).
Symbols follow the [notation
table](https://dmodverse.github.io/cppDE/articles/methods-overview.html#notation).
The relevant arguments are `method`, `derivMode` and `asaCheckpoints` of
[`cvode()`](https://dmodverse.github.io/cppDE/reference/cvode.md) and
`gradtol` of
[`adjointControl()`](https://dmodverse.github.io/cppDE/reference/adjointControl.md).

## Comparison with `cppODE()`

|  | [`cppODE()`](https://dmodverse.github.io/cppDE/reference/cppODE.md) | [`cvode()`](https://dmodverse.github.io/cppDE/reference/cvode.md) |
|:---|:---|:---|
| `method` | `bdf`, `adams`, `rb4`, `tsit5` | `bdf`, `adams` |
| `derivMode` | `forward`, `reverse`, `forward-forward`, `forward-reverse` | `forward`, `reverse` |
| forward sensitivities | dual numbers | sensitivity equations, JVPs |
| reverse mode | discrete adjoint of the computed steps | continuous adjoint (CVODES ASA) |
| `sensErrCon` | `TRUE` or `FALSE` | `TRUE` |
| second order | forward over forward, forward over reverse | none |
| reverse options | `keepStore`, `store`, [`adjointControl()`](https://dmodverse.github.io/cppDE/reference/adjointControl.md) | `asaCheckpoints`, `adjointControl(gradtol = )` |
| libraries | LAPACK; KLU optional | SUNDIALS \\\ge 6.0\\; KLU optional |

The two ODE backends, which share the model arguments and
[`solveODE()`](https://dmodverse.github.io/cppDE/reference/solveODE.md).
JVP: Jacobian-vector product. {.table}

## Shared code and arguments

The following components are shared with
[`cppODE()`](https://dmodverse.github.io/cppDE/reference/cppODE.md):

- the code generator with \\J = \partial f / \partial x\\ from the
  [expression
  graph](https://dmodverse.github.io/cppDE/articles/methods-codegen.html#codegen),
  and the linear solvers, KLU or dense LAPACK;
- the arguments `events`, `forcings`, `rootfunc`, `fixed` and the
  returned object;
- the shapes of `tangent` and the chain rule of [Forward
  (2)](https://dmodverse.github.io/cppDE/articles/methods-forward.html#eq-sensitivity-theta).

## Differences between the backends

**Sensitivity right-hand side.** CVODES integrates \\ \dot S_k = J(x,
p)\\ S_k + \frac{\partial f}{\partial p_k}, \qquad k = 1, \dots, n_p,
\tag{1} \\ as one generated Jacobian-vector product of \\f\\ per
direction \\(S_k, \partial p/\partial\theta_k)\\, without forming \\J\\.
[`cppODE()`](https://dmodverse.github.io/cppDE/reference/cppODE.md)
evaluates \\f\\ on a dual-typed state, [Forward
(1)](https://dmodverse.github.io/cppDE/articles/methods-forward.html#eq-sensitivity-p),
for all directions in one pass.

**Events.** Generated code outside CVODES applies the first-order Heun
transport [Events
(2)](https://dmodverse.github.io/cppDE/articles/methods-events.html#eq-fixed-heun)
with the firing time [Events
(4)](https://dmodverse.github.io/cppDE/articles/methods-events.html#eq-dt-star-first).
CVODES re-initializes the sensitivities from the result.

## Adjoint sensitivity analysis

`cvode(..., derivMode = "reverse")` compiles the CVODES adjoint
sensitivity analysis (ASA) instead of forward sensitivities and returns
the `$cotangent` [Reverse
(1)](https://dmodverse.github.io/cppDE/articles/methods-reverse.html#eq-adjoint-contraction)
of a native reverse solve, with the states first. The remainder of the
call, including the batch entry point, is unchanged.

**Backward problem.** CVODES integrates [Reverse
(2)](https://dmodverse.github.io/cppDE/articles/methods-reverse.html#eq-adjoint-ode)
as a separate ODE [\[1\]](#ref-cao2003adjoint). The right-hand sides are
generated as vector-Jacobian products of \\f\\ ([code
generation](https://dmodverse.github.io/cppDE/articles/methods-codegen.html#codegen))
without forming \\J\\: \\ \dot\lambda = -\left(\frac{\partial
f}{\partial x}\right)^{\\\mathsf T}\\\lambda, \qquad \dot q =
-\left(\frac{\partial f}{\partial p}\right)^{\\\mathsf T}\\\lambda,
\tag{2} \\ where the second equation is the quadrature [Reverse
(5)](https://dmodverse.github.io/cppDE/articles/methods-reverse.html#eq-adjoint-quadrature)
with \\q(T) = 0\\. Both equations are integrated from \\T\\ to \\t_0\\,
and \\\lambda(t_0)\\ and \\q(t_0)\\ are the state and parameter parts of
the gradient. The backward problem is solved by BDF at the tolerances of
the call. By default, \\q\\ is excluded from the error test, since
gradient entries of very different scales would stall the backward step
if tested against `reltol` alone. `adjointControl(gradtol = )` includes
\\q\\ with `gradtol` as absolute tolerance. The step size then controls
the gradient error, as the [checked
sweep](https://dmodverse.github.io/cppDE/articles/methods-reverse-checks.html#refine)
of the native mode does for discrete steps.

**Checkpoints.** CVODES stores a checkpoint every `asaCheckpoints`
accepted steps (default \\200\\), a trade-off between memory and
re-integration. Between checkpoints, \\x(t)\\ is recovered by
re-integration from the earlier checkpoint and interpolation. Since the
states are interpolated, the gradient is not the derivative of any
discretization performed. It agrees with both the exact gradient and the
derivative of the reported value to within \\O(\mathrm{tol})\\.

**Jumps at observations.** \\\lambda\\ is initialized with the last
cotangent row. At each earlier observation the corresponding row is
added, which is the jump condition of [Reverse
(2)](https://dmodverse.github.io/cppDE/articles/methods-reverse.html#eq-adjoint-ode).

**Several cotangents.** Cotangent columns share the checkpoints but
require one backward integration each, whereas the native mode performs
one sweep over the stored steps per column.

**Events.** A model with events is integrated in segments between the
jumps. The sweep processes the segments in reverse order, each starting
from the adjoint of the later one after application of the transposed
jump. For \\x^+ = R(x^-, p, t^{\*})\\, the adjoint before the jump is
\\\lambda^- = (\partial_x R)^{\mathsf T}\lambda^+\\, and \\(\partial_p
R)^{\mathsf T}\lambda^+\\ is added to the gradient. Further terms arise
from a firing time that depends on \\p\\ or, for a root event, on the
state, as in [the adjoint of an
event](https://dmodverse.github.io/cppDE/articles/methods-reverse-events.html#event-adjoint)
of the native mode.

**Restrictions.** A reverse model provides no forward sensitivities, and
[`cvode()`](https://dmodverse.github.io/cppDE/reference/cvode.md)
provides no second-order derivatives. Hessians, or gradients consistent
with the returned value, require the native backend.

## References

\[1\]

Y. Cao, S. Li, L. Petzold, and R. Serban, “Adjoint sensitivity analysis
for differential-algebraic equations: The adjoint DAE system and its
numerical solution,” *SIAM Journal on Scientific Computing*, vol. 24,
no. 3, pp. 1076–1089, 2003, doi:
[10.1137/S1064827501380630](https://doi.org/10.1137/S1064827501380630).
