# Events in reverse mode

This article describes the adjoint of an event to first and second
order. Symbols follow the [notation
table](https://dmodverse.github.io/cppDE/articles/methods-overview.html#notation).
The relevant arguments are `events` and `derivMode = "reverse"` or
`"forward-reverse"` of
[`cppODE()`](https://dmodverse.github.io/cppDE/reference/cppODE.md) and
`cotangent` of
[`solveODE()`](https://dmodverse.github.io/cppDE/reference/solveODE.md).
Derivatives are taken with respect to \\\theta = (x_0, p)\\; event times
\\t_e\\ and root functions \\h_e\\ depend on \\\theta\\ through \\p\\.

## Adjoint of an event

An event is a separate map between two steps. The [Heun
transport](https://dmodverse.github.io/cppDE/articles/methods-events.html#time-triggered-events)
shifts to the event surface, resets, and shifts back to the grid time,
each shift over the firing-time residual \\\delta t^{\*}\\, which is
zero in value with nonzero derivatives. It reduces to the saltation
relation \\ \mathrm{d}x^{+} = J_R\\\left(\mathrm{d}x^{-} + f^{-}\\
\delta t^{\*}\right) - f^{+}\\ \delta t^{\*}, \tag{1} \\ with \\R\\ the
resets and \\J_R = \partial R/\partial x\\ their Jacobian. For a root
event \\h_e(x, t, p) = 0\\, \\\delta t^{\*} = -(\nabla_x h_e \cdot
\mathrm{d}x + \partial h_e/\partial p \cdot \mathrm{d}p) / \dot h_e\\ by
the implicit function theorem; for a time-triggered event at \\t^{\*} =
t_e(p)\\, \\\delta t^{\*} = (\partial t_e/\partial p)\cdot
\mathrm{d}p\\.

Contracted with the cotangent \\\lambda^{+}\\ after the jump, the
\\\delta t^{\*}\\ terms of the linear map [(1)](#eq-saltation) combine
into one scalar \\\eta\\, \\ \eta = \left(\lambda^{+}\right)^{\mathsf T}
\left(J_R f^{-} - f^{+}\right), \qquad \lambda^{-} = J_R^{\mathsf
T}\lambda^{+} + \eta \left(\frac{\partial\\ \delta t^{\*}}{\partial
x}\right)^{\\\mathsf T}, \tag{2} \\ and \\\eta\\(\partial\\ \delta
t^{\*}/\partial p)^{\mathsf T}\\ is added to the parameter cotangent:

| event | state gains | parameters gain |
|:---|:---|:---|
| root | \\-(\eta/\dot h_e)\nabla_x h_e\\ | \\-(\eta/\dot h_e)\\\partial h_e/\partial p\\ |
| time-triggered | nothing | \\\eta\\\partial t_e/\partial p\\ |

\\J_R^{\mathsf T}\\ is applied reset by reset, in reverse order: a
replacement removes the component cotangent, an addition preserves it,
and a multiplication by \\v\\ scales it by \\v\\, plus the derivatives
of a state- or parameter-dependent \\v\\. To first order, the jump
requires no Jacobian of \\f\\.

**Time-dependent resets.** A reset value \\v\\ with explicit time
dependence is applied at \\t^{\*}\\ and varies with the firing time,
which results in a first-order contribution to \\\eta\\: \\
\frac{\partial x^{\*}\_{+}}{\partial t^{\*}} \\\supset\\ c\\
\frac{\partial v}{\partial t}, \qquad c = \begin{cases} 1 & \text{add,}
\\ 1 & \text{replace,} \\ x^{\*}\_{k} & \text{multiply,}\end{cases}
\tag{3} \\ with \\x^{\*}\\ and \\x^{\*}\_{+}\\ the states at \\t^{\*}\\
before and after the reset and \\k\\ the reset component. Such a value
depends directly on \\t^{\*}\\ and is accurate to the root tolerance,
not to the integration tolerance.

**Restart.** Multistep methods restart after a jump from \\z_0 = x\\,
\\z_1 = h\\ f(x, t)\\, with all other slots zero and \\h\\ the first
step size. The history cotangent \\\bar z_j\\ therefore collapses onto
\\x\\: \\ \bar x = \bar z_0 + h\\ J^{\mathsf T} \bar z_1, \qquad \bar p
= h \left(\frac{\partial f}{\partial p}\right)^{\\\mathsf T} \bar z_1,
\tag{4} \\ and higher slots do not contribute, as at the start of the
trajectory.

## Second order at an event

\\\delta t^{\*}\\ is zero in value with a nonzero first derivative, so
\\ (\delta t^{\*})^{2} = 0, \qquad \mathrm{d}(\delta t^{\*})^{2} = 2\\
\delta t^{\*}\\\mathrm{d}\\\delta t^{\*} = 0, \qquad
\mathrm{d}^{2}(\delta t^{\*})^{2} = 2\\(\mathrm{d}\\\delta t^{\*})^{2}
\neq 0 : \tag{5} \\ terms of order \\(\delta t^{\*})^{2}\\ vanish in the
gradient but not in the Hessian. The Hessian of `"forward-reverse"`
therefore transposes the full transport [Events
(2)](https://dmodverse.github.io/cppDE/articles/methods-events.html#eq-fixed-heun),
assignment by assignment, not the saltation relation
[(1)](#eq-saltation). Four contributions appear only at second order.

**Curvature of the shift.** Each half of the transport is a Heun step,
\\ x^{\*} = x^{-} + f^{-}\\ \delta t^{\*} + \tfrac{1}{2}\\ \kappa^{-}\\
(\delta t^{\*})^{2}, \qquad \kappa = \frac{\partial f}{\partial x} f +
\frac{\partial f}{\partial t} . \tag{6} \\

**Motion of the post-jump state.** The transpose evaluates \\f^{+}\\ at
the state after the event. The derivative of this state with respect to
the firing time is the factor of \\\delta t^{\*}\\ in
[(1)](#eq-saltation), \\ \frac{\partial x^{+}}{\partial t^{\*}} = J_R
f^{-} - f^{+} . \tag{7} \\

**Quadrature.** The integrand \\q\_{k} = (\partial f/\partial
p\_{k})^{\mathsf T}\lambda\\ of the parameter cotangent \\\bar p_k\\
jumps at \\t^{\*}\\, and the moving split point contributes \\
\frac{\partial \bar p\_{k}}{\partial \theta} \\\supset\\ \Big(
q\_{k}(t^{\*-}) - q\_{k}(t^{\*+}) \Big)\\ \frac{\partial
t^{\*}}{\partial \theta} , \tag{8} \\ which is nonzero only for
parameters whose \\\partial f / \partial p\_{k}\\ depends on a reset
state.

**Residual of a root event.** Since \\\dot h_e = \partial h_e/\partial
t + \nabla_x h_e \cdot f\\ depends on the state, \\ \frac{\partial\\
\delta t^{\*}}{\partial x} = -\frac{\nabla_x h_e}{\dot h_e} -
\frac{\delta t^{\*}}{\dot h_e}\\ \nabla_x \dot h_e , \qquad \nabla_x
\dot h_e = \nabla_x \frac{\partial h_e}{\partial t} + \left(\nabla_x^{2}
h_e\right) f + J^{\mathsf T}\nabla_x h_e , \tag{9} \\ where the second
term vanishes in the gradient but contributes fully to the Hessian.

## Moving event rows

If \\t^{\*}\\ depends on a parameter, the time of the output row at the
firing time varies with this parameter. A functional \\w^{\mathsf T} x\\
seeded on that row compares states at different times for different
parameters and has no derivative, whereas a cotangent on the requested
output times is well posed.

## References
