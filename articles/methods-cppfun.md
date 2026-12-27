# Derivative directions of cppFUN()

Here \\x\\ denotes the variables of the function, not ODE states; other
symbols are those of the [notation
table](https://dmodverse.github.io/cppDE/articles/methods-overview.html#notation).
The R interface consists of
[`cppFUN()`](https://dmodverse.github.io/cppDE/reference/cppFUN.md) and
[`evaluateMany()`](https://dmodverse.github.io/cppDE/reference/evaluateMany.md).

[`cppFUN()`](https://dmodverse.github.io/cppDE/reference/cppFUN.md)
compiles an algebraic system \\ y_i = g_i(x_1, \dots, x\_{n_x}, p_1,
\dots, p\_{n_p}), \qquad i = 1, \dots, n_y, \tag{1} \\ together with the
first and second derivatives of \\g\\, which are named as the
derivatives of
[`solveODE()`](https://dmodverse.github.io/cppDE/reference/solveODE.md).
The variables \\x\\ are the rows of an \\n\_{\mathrm{obs}} \times n_x\\
matrix, one per observation; the parameters \\p\\ are shared by all
rows. Typical applications are observation maps and reparameterizations
\\(x_0, p) = \Phi(\theta)\\, whose Jacobian is the tangent of [Forward
(2)](https://dmodverse.github.io/cppDE/articles/methods-forward.html#eq-sensitivity-theta).

From the [expression
graph](https://dmodverse.github.io/cppDE/articles/methods-codegen.html#codegen)
the generator emits \\g\\ for one observation, evaluated on `double`,
dual numbers and nested dual numbers, and the vector-Jacobian product as
a reverse sweep on the same graph, evaluated on `double` and dual
numbers.

## Entry points and derivative directions

`derivMode` specifies the derivative products to be generated, any of
`"forward"` (default), `"reverse"` and `"forward-reverse"` (implies
`"reverse"`). `deriv` and `deriv2` control the first- and second-order
entries; `deriv2 = TRUE` requires `"forward"`.

| R function | direction | returns |
|:---|:---|:---|
| `func(x, p)` | any | \\y\\ |
| `jac(x, p[, tangentX, tangentP])` | forward | first derivatives |
| `hess(x, p[, tangentX, tangentP, hessianX, hessianP])` | forward | second derivatives |
| `evaluate(..., deriv2)` | forward | `y`, `tangent` and, with `deriv2 = TRUE`, `hessian` from one pass |
| `evaluateBatch(sets, cores, deriv2)` | forward | `evaluate` over a list of argument sets on OpenMP threads |
| `vjp(x, p, cotangent)` | reverse | `y`, `cotangentX`, `cotangentP` |
| `vjp(x, p, cotangent, tangentX, tangentP, curvature)` | forward-reverse | also `curvatureX`, `curvatureP` |

The functions of a
[`cppFUN()`](https://dmodverse.github.io/cppDE/reference/cppFUN.md)
object; `x`, `p` denote `vars`, `params`.
[`evaluateMany()`](https://dmodverse.github.io/cppDE/reference/evaluateMany.md)
evaluates one argument set for each of several objects in one parallel
region. {.table}

**Forward direction.** `jac` and `hess` return arrays
\\\[n\_{\mathrm{obs}}, n_y, M\]\\ and \\\[n\_{\mathrm{obs}}, n_y, M,
M\]\\. Tangents (next section) define the directions \\\theta \in
\mathbb{R}^M\\, by default the identity over the variables and
differentiated parameters.

**Reverse direction.** For a cotangent \\w\\ of the outputs,
\\\[n\_{\mathrm{obs}}, n_y\]\\ or \\\[n\_{\mathrm{obs}}, n_y,
n\_{\mathrm{seed}}\]\\, `vjp` returns the value \\y\\ and \\ (w_x)\_{o j
s} = \sum\_{i} w\_{o i s}\\ \frac{\partial g_i}{\partial x_j}(x_o, p),
\qquad (w_p)\_{k s} = \sum\_{o} \sum\_{i} w\_{o i s}\\ \frac{\partial
g_i}{\partial p_k}(x_o, p), \tag{2} \\ as `cotangentX` and `cotangentP`.
The computation requires one reverse sweep per observation and cotangent
column. The cost is independent of the number of upstream parameters,
and the Jacobian is not formed.

With input tangents \\v_x\\, \\v_p\\ in \\n\_{\mathrm{dir}}\\ directions
(`tangentX`, `tangentP`) or the derivative \\\dot w\\ of the cotangent
along them (`curvature`), `vjp` also returns \\
\frac{\mathrm{d}}{\mathrm{d}v}\bigl(w^{\mathsf T} J\bigr) = w^{\mathsf
T}\\\frac{\partial J}{\partial (x, p)}\\v + \dot w^{\mathsf T} J, \qquad
J = \frac{\partial g}{\partial (x, p)}, \tag{3} \\ as `curvatureX` and
`curvatureP`, computed forward over reverse ([second
derivatives](https://dmodverse.github.io/cppDE/articles/methods-forward-reverse.md))
without forming a Hessian.

## Tangent, hessian, cotangent and curvature

The upstream map \\\Phi: \theta \mapsto (x, p)\\ has the `tangent`
\\\partial\Phi(\theta)\\ and the `hessian` \\\partial^2\Phi(\theta)\\. A
scalar functional \\L\\ of the outputs has the `cotangent` \\\partial
L(y)\\ and the `curvature` \\\partial^2 L(y)\\\partial y\\, the
derivative of the cotangent along the tangent. Forward arguments are
defined on the inputs and reverse arguments on the outputs; the results
are defined on the respective other side.

| [`solveODE()`](https://dmodverse.github.io/cppDE/reference/solveODE.md) | [`cppFUN()`](https://dmodverse.github.io/cppDE/reference/cppFUN.md) argument | [`cppFUN()`](https://dmodverse.github.io/cppDE/reference/cppFUN.md) result |
|:---|:---|:---|
| `tangent` | `tangentX`, `tangentP` | `tangent` |
| `hessian` | `hessianX`, `hessianP` | `hessian` |
| `cotangent` | `cotangent` | `cotangentX`, `cotangentP` |
| `curvature` | `curvature` | `curvatureX`, `curvatureP` |

The four derivative objects in R.
[`solveODE()`](https://dmodverse.github.io/cppDE/reference/solveODE.md)
uses one name for argument and result;
[`cppFUN()`](https://dmodverse.github.io/cppDE/reference/cppFUN.md)
results are elements of the lists from `evaluate` and `vjp`. {.table}

**Chain rule.** Tangent and hessian of the inputs are each divided into
two blocks:

- `tangentX[obs, name, theta]`: \\\partial x_i/\partial\theta_a\\, per
  observation row;
- `tangentP[name, theta]`: \\\partial p_j/\partial\theta_a\\, shared by
  all observations;
- `hessianX[obs, name, theta1, theta2]`: \\\partial^2
  x_i/\partial\theta_a\partial\theta_b\\, optional, zero by default;
- `hessianP[name, theta1, theta2]`: \\\partial^2
  p_j/\partial\theta_a\partial\theta_b\\, optional, zero by default.

Alternatively, they can be supplied as the attributes `deriv` and
`deriv2` of variables and parameters. Parameters in `fixed` and symbols
absent from the tangent have zero tangent rows.

With the tangent \\\partial\Phi \in \mathbb{R}^{n\_{\mathrm{obs}} \times
n\_{\mathrm{diff}} \times M}\\ over the \\n\_{\mathrm{diff}} = n_x +
n_p\\ inputs and the hessian \\\partial^2\Phi\\, the chain rule yields
the Jacobian \\ \frac{\partial y}{\partial\theta}\bigg\|\_{\mathrm{obs}}
= J\bigl(x\_{\mathrm{obs}}, p\bigr) \cdot \partial\Phi\_{\mathrm{obs}},
\tag{4} \\ and the Hessian of output \\i\\ \\ \frac{\partial^2
y_i}{\partial\theta\\\partial\theta^{\mathsf T}}\bigg\|\_{\mathrm{obs}}
= \partial\Phi\_{\mathrm{obs}}^{\mathsf T} \\
H_i\bigl(x\_{\mathrm{obs}}, p\bigr) \\ \partial\Phi\_{\mathrm{obs}} +
\sum\_{j} J\_{i, j}\bigl(x\_{\mathrm{obs}}, p\bigr) \\
\partial^2\Phi\_{\mathrm{obs}, j, \cdot, \cdot}, \tag{5} \\ whose second
term vanishes for affine \\\Phi\\. Neither \\J\\ nor \\H\\ is formed:
seeding the dual tangent slots yields both contractions in one
evaluation of \\g\\ ([dual
numbers](https://dmodverse.github.io/cppDE/articles/methods-forward.md)).

## Pass-through of unmodeled inputs

With `attach.input = TRUE`, inputs that are not variables or parameters
of [(1)](#eq-funcpp) are passed to the output unchanged. The values are
copied, the Jacobian rows are zero for a variable and the identity for a
parameter, and the Hessian rows are zero.
