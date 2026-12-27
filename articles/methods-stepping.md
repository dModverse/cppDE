# Stepping and error control

The relevant arguments are `method`, `useNDF` and `sparse` of
[`cppODE()`](https://dmodverse.github.io/cppDE/reference/cppODE.md) and
`abstol`, `reltol`, `maxOrder`, `stald` and `sensErrCon` of
[`solveODE()`](https://dmodverse.github.io/cppDE/reference/solveODE.md).
Symbols follow the [notation
table](https://dmodverse.github.io/cppDE/articles/methods-overview.html#notation).

## Initial-value problem

[`cppODE()`](https://dmodverse.github.io/cppDE/reference/cppODE.md)
solves \\ \dot{x} = f(x, p, t), \qquad x(t_0) = x_0, \tag{1} \\ where
\\f\\ depends explicitly on time in the presence of forcings. Step \\n\\
advances \\x_n\\ at \\t_n\\ to \\x\_{n+1}\\ at \\t\_{n+1} = t_n + h_n\\
([coefficients](https://dmodverse.github.io/cppDE/articles/methods-coefficients.md)).

## Stiffness and the choice of method

On \\\dot y = \lambda y\\, \\\lambda \in \mathbb{C}^-\\, a one-step
method multiplies \\y\\ per step by \\R(z)\\, \\z = h \lambda\\. The
method is

- *A-stable* if \\\|R(z)\| \le 1\\ on the left half-plane, so the
  solution decays with the exact one at any step size;
- *A(\\\varphi\\)-stable* if the bound holds on the wedge \\\\ z \in
  \mathbb{C} : \|\arg(-z)\| \le \varphi \\\\ for some \\\varphi \<
  90^{\circ}\\;
- *L-stable* if A-stable with \\R(z) \to 0\\ as \\\operatorname{Re}(z)
  \to -\infty\\, which damps very stiff transients within one step.

Problem [(1)](#eq-ivp) is *stiff* when stability, not accuracy, limits
an explicit step: the products \\h \lambda_k\\, with \\\lambda_k\\ the
eigenvalues of \\J\\ along the trajectory, must remain in the stability
domain. Kinetic networks with rate constants spanning orders of
magnitude and many discretized parabolic PDEs are stiff.

| `method` | family | order | suits |
|:---|:---|:---|:---|
| `"bdf"` (default) | implicit multistep | 1 to 5 | stiff problems; `sparse = TRUE` for large sparse Jacobians |
| `"adams"` | implicit multistep | 1 to 12 | non-stiff, smooth problems over long horizons |
| `"rb4"` | linearly implicit single-step | 4 | stiff problems of moderate dimension with frequent events |
| `"tsit5"` | explicit single-step | 5 | non-stiff problems with an expensive right-hand side |

The methods of
[`cppODE()`](https://dmodverse.github.io/cppDE/reference/cppODE.md).
{.table}

## Multistep methods

A linear multistep method of order \\q\\ combines \\\\x\_{n+1-j},
f\_{n+1-j}\\\_{j=0}^{q}\\ linearly, with few right-hand-side evaluations
per step. cppDE stores the history in the Nordsieck form of SUNDIALS
[\[1\]](#ref-hindmarsh2005sundials), the scaled derivatives at \\t_n\\,
\\ z =\left(x_n,\\ h_n \dot{x}\_n,\\ \dfrac{h_n^2}{2!} \ddot{x}\_n,
\\\dots,\\ \dfrac{h_n^{q}}{q!} x_n^{(q)} \right), \\ so that a change of
step size or order is a linear transformation of \\z\\.

### Backward Differentiation Formula (`bdf`)

The BDF of order \\q\\ defines \\x\_{n+1}\\ implicitly by \\
\sum\_{j=0}^{q} \alpha_j\\ x\_{n+1-j} \\=\\ h_n\\ f(x\_{n+1}, t\_{n+1}),
\tag{2} \\ which is exact for polynomials of degree \\\le q\\ on the
past \\q+1\\ nodes. The method is A-stable for \\q \le 2\\ and
A(\\\varphi\\)-stable for \\q \in \\3,4,5\\\\ with \\\varphi\\ from
\\86^\circ\\ (\\q=3\\) to \\51^\circ\\ (\\q=5\\).

The corrector [(2)](#eq-bdf) is solved by simplified Newton iteration,
\\ W \Delta x^{(\nu)} = - s\\ \tilde r \left(x\_{n+1}^{(\nu)}\right),
\qquad x\_{n+1}^{(\nu+1)} = x\_{n+1}^{(\nu)} + \Delta x^{(\nu)}, \tag{3}
\\ with \\\tilde r\\ the residual of [(2)](#eq-bdf) divided by \\h_n
\beta_0\\, \\\beta_0 = 1/\alpha_0\\, and iteration matrix \\ W =
\frac{1}{\gamma_p}I - J\bigl(x_s, t_s\bigr), \tag{4} \\ where \\J\\ is
evaluated at the predicted \\x_s\\, \\t_s\\ of the step with the last
Jacobian evaluation and \\\gamma_p\\ is the value of \\h\beta_0\\ at the
last factorization. With \\\gamma = h_n\beta_0\\ of the current step,
the scale \\s = (\gamma/\gamma_p)\\ 2/(1 + \gamma/\gamma_p)\\ (BDF) or
\\s = \gamma/\gamma_p\\ (Adams) compensates for the outdated
\\\gamma_p\\. The factorization of \\W\\ dominates the step cost and is
reused across steps with the setup and convergence tests of CVODE. Like
the step size, \\W\\ is a solver decision and is differentiated neither
in the forward sensitivities nor in the reverse sweep ([Forward
sensitivities](https://dmodverse.github.io/cppDE/articles/methods-forward.html#corrector),
[Reverse
mode](https://dmodverse.github.io/cppDE/articles/methods-reverse.html#adjoint-of-the-step-map)).

The default Numerical Differentiation Formula (NDF)
[\[2\]](#ref-MATLABODESuite) adds to the corrector a multiple \\\kappa_q
H_q\\(x\_{n+1} - x\_{n+1}^{\mathrm{pred}})\\ of the predictor error,
\\H_q = \sum\_{m=1}^{q} 1/m\\
([coefficients](https://dmodverse.github.io/cppDE/articles/methods-coefficients.html#bdf-coeffs)).
At equal accuracy, the step size increases by \\26\\\\\\ over BDF for
\\q \le 3\\ and by \\12\\\\\\ for \\q = 4\\, with a small reduction of
the stability angle. `useNDF = FALSE` selects BDF (\\\kappa_q \equiv
0\\).

### Adams-Moulton (`adams`)

Adams-Moulton integrates the interpolant of \\f\\ through
\\\\(t\_{n+1-j}, f\_{n+1-j})\\\_{j=0}^{q}\\ over \\\[t_n, t\_{n+1}\]\\,
\\ x\_{n+1} \\=\\ x_n \\+\\ h_n \sum\_{j=0}^{q} \beta_j\\ f(x\_{n+1-j},
t\_{n+1-j}), \tag{5} \\ which is implicit through the \\j=0\\ term and
is solved by the Newton iteration [(3)](#eq-newton) with the Adams
weight \\\beta_0\\, as in CVODES with a linear solver. The stability
domain shrinks with the order and for \\q \ge 3\\ contains no wedge of
\\\mathbb{C}^-\\.

## Single-step methods

Single-step methods store only the current state, attain order \\q \>
1\\ through internal stages, and restart at full order after an event,
whereas multistep methods rebuild the Nordsieck history from order
\\1\\.

### Rosenbrock (`rb4`)

A Rosenbrock method linearizes the implicit Runge-Kutta condition about
\\(x_n, t_n)\\; the \\s\\ stages \\k_i\\ solve \\ W k_i = f\left(x_n +
\sum\_{j\<i} \alpha\_{ij}\\ k_j,\\ t_n + c_i\\ h_n \right) +
\dfrac{1}{h_n} \sum\_{j\<i} \gamma\_{ij}\\ k_j + h_n\\ d_i\\
\dfrac{\partial f}{\partial t}(x_n, t_n), \tag{6} \\ with iteration
matrix \\ W = \frac{1}{\gamma\\ h_n}I - J(x_n, t_n) \tag{7} \\ and the
[order-\\4\\
coefficients](https://dmodverse.github.io/cppDE/articles/methods-coefficients.html#ros-coeffs)
\\\alpha\_{ij}\\, \\\gamma\_{ij}\\, \\c_i\\, \\d_i\\ and \\\gamma\\ of
Hairer and Wanner [\[3, Sec. IV.7\]](#ref-hairer2010solving). The
advanced solution and embedded estimate are \\ x\_{n+1} = x_n +
\sum\_{i=1}^{s} m_i\\ k_i, \qquad \hat{x}\_{n+1} \\=\\ x_n +
\sum\_{i=1}^{s} \hat{m}\_i\\ k_i. \\ The method is L-stable, and the
embedded estimate \\\hat x\_{n+1}\\ has order \\3\\. Each stage
[(6)](#eq-rosenbrock-stage) requires one linear solve without Newton
iteration; an accepted step requires one evaluation of \\J\\, one
factorization of \\W\\, six right-hand-side evaluations and six
back-substitutions.

### Tsitouras (`tsit5`)

The explicit \\5(4)\\ pair of Tsitouras [\[4\]](#ref-TSITOURAS2011770)
([coefficients](https://dmodverse.github.io/cppDE/articles/methods-coefficients.html#tsit5-coeffs))
has \\s = 7\\ stages \\ k_i = f\Bigl(x_n + h_n\sum\_{j\<i}a\_{ij}k_j,\\
t_n + c_i h_n\Bigr), \\ the solution of order \\5\\ and the embedded
estimate of order \\4\\, \\ x\_{n+1} = x_n + h_n \sum\_{i=1}^{7} b_i\\
k_i, \qquad \hat{x}\_{n+1} = x_n + h_n \sum\_{i=1}^{7} \hat{b}\_i\\ k_i.
\\ The last stage coincides with the first stage of the next step, \\k_7
= f(x\_{n+1}, t\_{n+1})\\, so that an accepted step requires six
right-hand-side evaluations and neither a Jacobian nor a linear solve.

## Adaptive step-size control

The local error estimate \\e\_{n+1}\\, in the single-step methods the
difference of \\x\_{n+1}\\ and \\\hat x\_{n+1}\\, is measured in the
weighted root-mean-square norm \\ \\ e\_{n+1} \\\_{\mathrm{WRMS}} =
\sqrt{\frac{1}{n_x} \sum\_{j=1}^{n_x} \left( \frac{e\_{n+1,j}}{w\_{j}}
\right)^{\\2}}, \qquad w\_{j} = \mathtt{abstol} +
\mathtt{reltol}\\\|x^{\mathrm{ref}}\_{j}\|, \tag{8} \\ where
\\x^{\mathrm{ref}}\\ is \\x_n\\ in BDF/NDF and Adams, as in CVODE, and
\\\max(\|x_n\|, \|x\_{n+1}\|)\\ componentwise in the single-step
methods. A step is accepted when \\\\ e\_{n+1} \\\_{\mathrm{WRMS}} \le
1\\.

The single-step methods use the proportional-integral (PI) controller of
[\[3\]](#ref-hairer2010solving). With \\\varepsilon\_{n+1} = \\ e\_{n+1}
\\\_{\mathrm{WRMS}}\\ and \\\hat q\\ the embedded order (\\3\\
Rosenbrock4, \\4\\ Tsit5), an accepted step sets \\ h\_{n+1} = h_n\\ S\\
\varepsilon\_{n+1}^{-(k_P+k_I)}\\\varepsilon\_{n}^{\\k_I}, \qquad k_P =
\frac{0.7}{\hat q+1}, \quad k_I = \frac{0.4}{\hat q+1}, \\ with \\S =
0.9\\ and the ratio \\h\_{n+1}/h_n\\ restricted to \\\[0.2, 5\]\\. The
first step and the steps around a rejection use the integral factor
\\S\\\varepsilon\_{n+1}^{-1/(\hat q+1)}\\ alone.

The multistep methods use the step-size and order selection of CVODE.
The error estimates at the orders \\q-1\\, \\q\\ and \\q+1\\ determine
the step size permitted at each order. The order with the largest step
size is selected for the next step, and \\h\\ remains unchanged for a
gain below \\1.5\\. The order is bounded by \\5\\ for BDF/NDF and \\12\\
for Adams, or by a smaller `maxOrder`.

For \\q \ge 3\\ the stability domain of BDF excludes a wedge around the
imaginary axis. On weakly damped stiff oscillations the error test then
rejects steps and shrinks \\h\\ where a lower order would be stable.
`stald = TRUE` adds the stability limit detection of CVODE
[\[1\]](#ref-hindmarsh2005sundials): from order \\3\\ on, the scaled
derivatives of the last five steps determine the magnitude \\r\\ of the
dominant root of error propagation, and \\r \> 0.98\\ lowers the order
by one. The estimate adds computational cost to every step and is
disabled by default.

### The first step

The first step is bounded by the curvature of the solution and by the
relative change permitted in one Euler step. Generated code evaluates
the second derivative along the trajectory, \\\ddot x = \partial
f/\partial t + J f\\. All norms use the weights \\\mathtt{abstol} +
\mathtt{reltol}\\\|x_0\|\\ and include the sensitivities with
`sensErrCon = TRUE`.

- Multistep methods use the CVODES routine `cvHin`, \\h =
  \tfrac12\sqrt{2/\\\ddot x\\}\\, or a smaller step where the root
  exceeds the upper bound \\h\_{\mathrm{ub}}\\. This bound is a tenth of
  the interval, or the step at which an Euler step changes some
  component by a tenth of the component value plus the weight, if that
  is smaller. A component that starts at zero with a non-zero rate
  therefore bounds the step by about `abstol` over that rate.
- Single-step methods follow [\[5\]](#ref-hairer2008solving), Algorithm
  II.4.4, \\ h = \min\left(\frac{\\x_0\\}{\\f_0\\},\\
  \Bigl(\frac{0.01}{\max(\\f_0\\, \\\ddot x\\)}\Bigr)^{1/2},\\
  h\_{\mathrm{ub}}\right), \\ with \\f_0 = f(x_0, p, t_0)\\; the bound
  \\h\_{\mathrm{ub}}\\ then assesses a component that starts at zero by
  the change over a trial step instead.

After an event, every method computes a new first step by `cvHin` from
the post-event state.

## Dense output

The solution at output times inside an accepted step is interpolated
without right-hand-side evaluations. With \\\tau = (t - t_n)/h_n \in
\[0, 1\]\\:

- Tsit5: the cubic Hermite interpolant through \\x_n\\, \\x\_{n+1}\\ and
  the derivatives \\k_1\\, \\k_7\\.
- Rosenbrock4: the stage-based cubic of Hairer and Wanner
  [\[3\]](#ref-hairer2010solving), \\ x(t) = (1-\tau)\\ x_n +
  \tau\bigl(x\_{n+1} + (1-\tau)(u_3 + \tau\\ u_4)\bigr), \qquad u_3 =
  \sum\_{i=1}^{5} d_i^{(2)} k_i, \quad u_4 = \sum\_{i=1}^{5} d_i^{(3)}
  k_i, \\ with the [dense-output
  coefficients](https://dmodverse.github.io/cppDE/articles/methods-coefficients.html#ros-coeffs).
- BDF/NDF and Adams: the Nordsieck polynomial of degree \\q\\ after the
  step, slots \\z_j\\ at \\t\_{n+1}\\ scaled with \\h_n\\, \\ x(t) =
  \sum\_{j=0}^{q} z\_{j}\\ \Bigl(\frac{t - t\_{n+1}}{h_n}\Bigr)^{j}. \\

The interpolant order is \\3\\ for the single-step methods, below the
step order (\\5\\ Tsit5, \\4\\ Rosenbrock4), and \\q\\ for the multistep
methods.

## References

\[1\]

A. C. Hindmarsh *et al.*, “SUNDIALS: Suite of nonlinear and
differential/algebraic equation solvers,” *ACM Transactions on
Mathematical Software (TOMS)*, vol. 31, no. 3, pp. 363–396, 2005, doi:
[10.1145/1089014.1089020](https://doi.org/10.1145/1089014.1089020).

\[2\]

L. F. Shampine and M. W. Reichelt, “The MATLAB ODE suite,” *SIAM Journal
on Scientific Computing*, vol. 18, no. 1, pp. 1–22, 1997, doi:
[10.1137/S1064827594276424](https://doi.org/10.1137/S1064827594276424).

\[3\]

E. Hairer and G. Wanner, *Solving ordinary differential equations II:
Stiff and differential-algebraic problems*, 2nd ed. in Springer series
in computational mathematics, no. 14. Springer, 1996. doi:
[10.1007/978-3-642-05221-7](https://doi.org/10.1007/978-3-642-05221-7).

\[4\]

Ch. Tsitouras, “Runge–Kutta pairs of order 5(4) satisfying only the
first column simplifying assumption,” *Computers & Mathematics with
Applications*, vol. 62, no. 2, pp. 770–775, 2011, doi:
[10.1016/j.camwa.2011.06.002](https://doi.org/10.1016/j.camwa.2011.06.002).

\[5\]

E. Hairer, S. P. Nørsett, and G. Wanner, *Solving ordinary differential
equations I: Nonstiff problems*, 2nd ed. in Springer series in
computational mathematics, no. 8. Springer, 1993. doi:
[10.1007/978-3-540-78862-1](https://doi.org/10.1007/978-3-540-78862-1).
