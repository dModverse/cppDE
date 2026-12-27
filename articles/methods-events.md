# Events, switches and saltation

Symbols are those of the [notation
table](https://dmodverse.github.io/cppDE/articles/methods-overview.html#notation).
The R interface consists of `events` and the comparisons, `Heaviside()`
and [`sign()`](https://rdrr.io/r/base/sign.html) in the `rhs` of
[`cppODE()`](https://dmodverse.github.io/cppDE/reference/cppODE.md), and
of `roottol` and `maxroot` of
[`solveODE()`](https://dmodverse.github.io/cppDE/reference/solveODE.md).

A *time-triggered event* fires at \\t^{\*} = t_e(\theta)\\, a
closed-form expression. A *root-triggered event* fires where a root
function \\h_e(x, t, \theta)\\ crosses zero, at \\t^{\*}(\theta)\\
defined by \\h_e(x(t^{\*}), t^{\*}, \theta) = 0\\. Both types apply a
reset \\ x^{+} = R(x^{-}, t), \\ such as a dose, a clip to non-negative
values or a change of regime.

## Restart after an event

Single-step methods (Rosenbrock4, Tsit5) resume at full order. Multistep
methods (BDF/NDF, Adams) restart at order \\1\\ and rebuild the
Nordsieck array over several steps, which dominates the cost under
frequent events. Every method re-estimates the step size from the
post-event state, as for [the first
step](https://dmodverse.github.io/cppDE/articles/methods-stepping.html#the-first-step).

## Sensitivity transport across a discontinuity

The update \\S\_\theta^{+} = (\partial R/\partial x)\\S\_\theta^{-}\\
neglects the \\\theta\\-dependence of the firing time. With \\f^{-}\\
the right-hand side at \\x^{-}\\ and \\f^{+}\\ that at \\R(x^{-},
t^{\*})\\, this dependence adds two drifts of order \\f^{\pm}\\(\partial
t^{\*}/\partial \theta)\\:

1.  *Pre-event drift:* \\x^{-}\\ is propagated along \\f^{-}\\ from the
    grid time \\t\_\*^{(0)} := \mathrm{scalar}(t^{\*})\\ to \\t^{\*}\\,
    over \\\delta t^{\*} = t^{\*} - t\_\*^{(0)}\\, which is zero in
    value but not in the \\\theta\\-derivatives.
2.  *Post-event drift:* \\R(x^{-}, t^{\*})\\ is propagated along
    \\f^{+}\\ from \\t^{\*}\\ back to the grid time, over \\-\delta
    t^{\*}\\.

To first order, the two drifts yield the [saltation matrix](#saltation).
cppDE applies forward drift, reset and backward drift in dual
arithmetic. Each drift is one step of Heun’s method (explicit
trapezoidal rule), so that the transport also yields the second order.
The value of the state is that of the plain reset. \\\delta t^{\*}\\ is
obtained from \\t_e(\theta)\\ or, for a root, from the implicit function
theorem.

## Time-triggered events

The model is integrated up to \\t\_\*^{(0)} := \mathrm{scalar}(t_e)\\,
and the residual \\ \delta t^{\*} = t_e(\theta) - t\_\*^{(0)}, \qquad
\mathrm{scalar}(\delta t^{\*}) = 0, \tag{1} \\ is treated as a dual
number with tangents \\\partial t_e/\partial \theta_a\\ and \\\partial^2
t_e/\partial \theta_a \partial \theta_b\\. The state \\x^{-}\\ at
\\t\_\*^{(0)}\\ has the pre-event sensitivities \\S\_\theta\\ as
tangents. The transport reads \\ \begin{aligned} &\text{forward:}\quad
f_1 = f(x^{-}, t\_\*^{(0)}), \quad x_E = x^{-} + f_1\\\delta t^{\*},
\quad f_2 = f(x_E, t^{\*}), \\ &\hphantom{\text{forward:}\quad} x^{\*} =
x^{-} + \tfrac{1}{2}(f_1 + f_2)\\\delta t^{\*}, \\ &\text{reset:}\quad
x^{\*}\_{+} = R(x^{\*}, t^{\*}), \\ &\text{backward:}\quad \tilde f_1 =
f(x^{\*}\_{+}, t^{\*}), \quad x_B = x^{\*}\_{+} - \tilde f_1\\\delta
t^{\*}, \quad \tilde f_2 = f(x_B, t\_\*^{(0)}), \\
&\hphantom{\text{backward:}\quad} x^{+} = x^{\*}\_{+} -
\tfrac{1}{2}(\tilde f_1 + \tilde f_2)\\\delta t^{\*}. \end{aligned}
\tag{2} \\ An Euler step suffices at first order. At second order the
curvature term \\ \tfrac{1}{2}\bigl(J\\f + \partial f/\partial
t\bigr)\\(\delta t^{\*})^{2} \\ remains, because \\(\delta t^{\*})^{2}\\
has the mixed derivative \\ \frac{\partial^{2}(\delta
t^{\*})^{2}}{\partial \theta_a\\\partial \theta_b} = 2\\ \frac{\partial
t_e}{\partial \theta_a}\\ \frac{\partial t_e}{\partial \theta_b}. \\
This term is supplied by the second Heun evaluation, at the shifted
state and time \\t^{\*}\\.

## Root-triggered events

The firing time \\t^{\*}(\theta)\\ of a root event is defined by \\
G(t^{\*}(\theta), \theta) := h_e\bigl(x(t^{\*}(\theta), \theta),
t^{\*}(\theta), \theta\bigr) = 0, \tag{3} \\ and the event is processed
in three steps: localization on the scalar trajectory, computation of
\\\delta t^{\*}\\ by the implicit function theorem, and transport
[(2)](#eq-fixed-heun).

### Localization of the root

\\h_e\\ is evaluated at the end of every accepted step and at every
output time. A sign change on \\\[t_n, t\_{n+1}\]\\, or \\h_e(x\_{n+1},
t\_{n+1}) = 0\\, is a crossing. A zero at the lower end is not counted,
so that an event does not fire again on the surface on which it was just
applied.

The crossing is refined by false position on the dense output of the
step, without right-hand-side evaluations, until the bracket is narrower
than `roottol`. The end of the bracket with the pre-crossing sign of
\\h_e\\ is \\t\_\*^{(0)} := \mathrm{scalar}(t^{\*})\\.

### Dual residual of the event time

For smooth \\G\\ with \\\partial G/\partial t \neq 0\\, the implicit
function theorem applied to [(3)](#eq-root-condition) yields \\
\frac{\partial t^{\*}}{\partial \theta} = -\frac{G\_\theta}{G_t} =
-\frac{\nabla_x h_e \cdot S\_\theta + \partial h_e/\partial \theta}
{\nabla_x h_e \cdot f + \partial h_e/\partial t}\bigg\|\_{\*}, \tag{4}
\\ with the rate \\\dot h_e\\ at the crossing as denominator. A
transversal crossing satisfies \\\dot h_e \neq 0\\. At a grazing
crossing, \\t^{\*}\\ is not differentiable in \\\theta\\, and the
fallback of simultaneous events applies. In dual arithmetic,
[(4)](#eq-dt-star-first) is the quotient \\ \delta t^{\*} =
-\frac{h_e(x^{-}, t\_\*^{(0)}, \theta)} {\dot h_e(x^{-}, t\_\*^{(0)},
\theta)}, \tag{5} \\ evaluated on the dual state and parameters at the
scalar grid time. The scalar value of the numerator is set to zero, so
that \\\delta t^{\*}\\ contains only derivatives.

At second order the quotient lacks the \\G\_{tt}\\ contribution, since
\\h_e\\ is evaluated at \\t\_\*^{(0)}\\, not at the dual time
\\t^{\*}\\. Expanding [(3)](#eq-root-condition) with \\\delta t^{\*} =
\delta t^{\*}\_{(1)} + \delta t^{\*}\_{(2)} + \cdots\\ and
\\G(t\_\*^{(0)}, \theta^{(0)}) = 0\\ yields \\ 0 = G_t\\\delta
t^{\*}\_{(2)} + \tfrac{1}{2} G\_{tt}\\(\delta t^{\*}\_{(1)})^{2} +
G\_{t\theta}\\\delta t^{\*}\_{(1)}\\\delta\theta + \tfrac{1}{2}
G\_{\theta\theta}\\\delta\theta^{2}, \\ of which the quotient supplies
the \\G\_{t\theta}\\ and \\G\_{\theta\theta}\\ terms. The corrected
update, which changes only second-order components, is \\ \delta t^{\*}
\leftarrow \delta t^{\*} - \tfrac{1}{2}\\\frac{G\_{tt}}{G_t}\\(\delta
t^{\*})^{2}, \tag{6} \\ with \\ G\_{tt} =
\frac{\mathrm{d}^{2}}{\mathrm{d} t^{2}} h_e\bigl(x(t), t,
\theta\bigr)\bigg\|\_{\*} \\ evaluated by generated code. The transport
[(2)](#eq-fixed-heun) then uses \\t^{\*} = t\_\*^{(0)} + \delta
t^{\*}\\.

### Simultaneous events

Crossings at the same \\t\_\*^{(0)}\\, within the localization
tolerance, share one forward shift, one \\\delta t^{\*}\\ and one
backward shift, with every reset between the shifts; the resets are
assumed to commute. \\\delta t^{\*}\\ is computed from the first of
these events with non-zero \\\dot h_e\\. If every \\\dot h_e\\ is zero,
\\\partial t^{\*}/\partial \theta\\ does not exist and the reset is
applied as a plain map.

### Conditions switched by a reset

A jump is not a crossing of the continuous solution, so every condition
is evaluated on both sides of a jump:

- a condition whose sign changes across the jump fires there, so that a
  reset can activate the next condition;
- a condition that was satisfied before the jump does not fire again;
- terminal conditions terminate the integration instead.

One transport applies the composition of these resets, with the
sensitivities of a time-triggered event at that time.

## Switches on states and time

\\f\\ switches where \\h_e(x, t, \theta)\\, a function of a state or the
time, changes sign: in a comparison whose sides differ by \\h_e\\, and
in \\\mathrm{Heaviside}(h_e)\\ or \\\mathrm{sign}(h_e)\\. Evaluated as
written, \\f\\ is discontinuous in \\x\\: a step across the switch fails
the error test until it is sufficiently short, and the sensitivities
neglect the dependence of the switching time on \\\theta\\.

The generated code therefore represents each condition by a *mode* \\m
\in \\0, 1\\\\, equal to \\1\\ where \\h_e \> 0\\ (or \\h_e \ge 0\\ for
a non-strict comparison); \\a \< b\\ is represented by the mode of \\h_e
= b - a\\. Between switches \\f(x, t; m)\\ is as smooth as the branches.
Equality and inequality remain as written, since they switch on a set of
measure zero.

A switch is a root event with condition \\h_e\\ and the identity as
reset. It is localized to a few floating-point numbers in \\t\\ rather
than to `roottol`, since the switching time enters the state through the
jump of \\f\\. The mode is set between forward and backward shift, so
that [(2)](#eq-fixed-heun) uses \\f^{-} = f(\\\cdot\\; m^{-})\\ and
\\f^{+} = f(\\\cdot\\; m^{+})\\. To first order this is the [saltation
matrix](#saltation) with \\\partial R/\partial x = I\\, \\ S\_\theta^{+}
= S\_\theta^{-} + (f^{-} - f^{+})\\ \frac{\partial t^{\*}}{\partial
\theta}, \qquad \frac{\partial t^{\*}}{\partial \theta} =
-\frac{\nabla_x h_e \cdot S\_\theta^{-} + \partial h_e/\partial \theta}
{\nabla_x h_e \cdot f^{-} + \partial h_e/\partial t}. \\ At a kink the
first-order jump vanishes, and the transport supplies the second-order
term from the jump of \\\partial f/\partial x\\.

The modes are determined from the state at the start of the solve and
after every reset. A switch generates no output row and does not count
toward `maxroot`.

### Sliding along a switching surface

On the surface, a switch is set to the side toward which both branches
move, as determined by the sign of \\\dot h_e = \partial h_e/\partial
t + \nabla_x h_e \cdot f\\ under each mode. For \\\dot
h\_{e,\mathrm{on}} \< 0 \< \dot h\_{e,\mathrm{off}}\\ the solution
slides [\[1\]](#ref-filippov1988differential) on \\ f = a\\
f\_{\mathrm{on}} + (1 - a)\\ f\_{\mathrm{off}}, \qquad a = \frac{\dot
h\_{e,\mathrm{off}}}{\dot h\_{e,\mathrm{off}} - \dot
h\_{e,\mathrm{on}}}, \\ with \\\dot h_e = 0\\. Sliding ends where \\a\\
reaches \\0\\ or \\1\\, which is another root, and the solution leaves
the surface to that side with continuous \\f\\. For switches that slide
simultaneously, the right-hand side is \\\sum_c w_c(a)\\ f_c\\ over the
mode combinations \\c\\, with \\w_c\\ the product of \\a_k\\ or \\1 -
a_k\\ over the sliding switches \\k\\. The coefficients \\a\\ are chosen
such that every sliding rate vanishes; if no such combination exists,
the solve terminates with an error. The weights are also dual numbers,
so that the sensitivities include the dependence of the weights on \\x\\
and \\\theta\\.

### Switches in the reverse mode and in `cvode()`

The reverse mode transposes a switch as a root event ([the adjoint of an
event](https://dmodverse.github.io/cppDE/articles/methods-reverse-events.html#event-adjoint)),
with \\f^{-}\\ and the derivatives of \\f^{-}\\ in the old mode and
\\f^{+}\\ in the new one. While sliding, the weights depend on the state
through the rates \\D_k(a) = \sum_c w_c(a)\\ \dot h\_{k,c}\\, which are
constrained to zero, \\\nabla a = -D_a^{-1} D_x\\, and the pullback of
\\\lambda\\ is \\ J^{\mathsf T}\lambda = \sum_c w_c\\ J_c^{\mathsf
T}\lambda - \sum_k u_k \sum_c w_c\\ \nabla \dot h\_{k,c}, \qquad u =
D_a^{-\mathsf T} b, \quad b_j = \frac{\partial f}{\partial
a_j}\cdot\lambda, \\ with \\\dot h\_{k,c}\\ the rate of switch \\k\\ at
combination \\c\\ and \\\nabla \dot h\_{k,c}\\ the generated gradient of
that rate. The pullback to the parameters is analogous.

[`cvode()`](https://dmodverse.github.io/cppDE/reference/cvode.md) passes
\\h_e\\ to the root finding of CVODES, sets the mode at the returned
root and adds \\(f^{-} - f^{+})\\\partial t^{\*}/\partial \theta\\ to
the sensitivities. Adjoint sensitivity analysis starts a new backward
problem at each switch. Sliding is treated by the same rule.

## Saltation matrix

The classical *saltation matrix* adds to \\\partial R/\partial x\\ a
term for the \\\theta\\-dependence of the firing time: \\ S\_\theta^{+}
= \frac{\partial R}{\partial x}\\S\_\theta^{-} + \left( \frac{\partial
R}{\partial t} + \frac{\partial R}{\partial x}\\f^{-} - f^{+} \right)
\frac{\partial t^{\*}}{\partial \theta}. \\ The first-order part of the
Heun transport is identical to this expression, with \\\partial
t^{\*}/\partial \theta = \partial t_e/\partial \theta\\ for
time-triggered events and [(4)](#eq-dt-star-first) for root events.

## References

\[1\]

A. F. Filippov, *Differential equations with discontinuous righthand
sides*. in Mathematics and its applications, no. 18. Kluwer Academic
Publishers, 1988. doi:
[10.1007/978-94-015-7793-9](https://doi.org/10.1007/978-94-015-7793-9).
