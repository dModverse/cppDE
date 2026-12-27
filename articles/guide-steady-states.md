# 5. Steady states

cppDE provides two methods for the computation of steady states:
integration of the ODE until the time derivatives vanish within
tolerance (`rootfunc = "equilibrate"`), with sensitivities, and the
direct solution of \\f(x, p) = 0\\ with
[`ptc()`](https://dmodverse.github.io/cppDE/reference/ptc.md), under
conservation laws.

``` r

library(cppDE)
library(ggplot2)
```

## Model definition

The decay chain with production `k0` of \\A\\ has the steady state \\A =
k_0/k_1\\, \\B = k_0/k_2\\. `rootfunc` of
[`cppODE()`](https://dmodverse.github.io/cppDE/reference/cppODE.md)
terminates the integration: `"equilibrate"` at steady state, a vector of
expressions at the first zero of any of them.
[`ptc()`](https://dmodverse.github.io/cppDE/reference/ptc.md) requires a
[`cppFUN()`](https://dmodverse.github.io/cppDE/reference/cppFUN.md)
object with forward derivatives, here the right-hand sides of an enzyme
\\E + S \rightleftharpoons ES \to E + P\\ with \\P \to S\\, and of a
bistable switch.

``` r

eqns  <- c(A = "k0 - k1*A", B = "k1*A - k2*B")
parms <- c(A = 1, B = 0, k0 = 1, k1 = 0.5, k2 = 0.2)

steady <- cppODE(eqns, rootfunc = "equilibrate", modelname = "g5_steady", compile = FALSE)
cross  <- cppODE(eqns, rootfunc = "A - B", modelname = "g5_cross", compile = FALSE)

enzyme <- c(E  = "-kon*E*S + (koff + kcat)*ES",
            S  = "-kon*E*S + koff*ES + kback*P",
            ES = " kon*E*S - (koff + kcat)*ES",
            P  = " kcat*ES - kback*P")
enz <- cppFUN(enzyme, variables = names(enzyme),
              parameters = c("kon", "koff", "kcat", "kback"), modelname = "g5_enzyme")
switch1 <- cppFUN(c(x = "a + b*x^2/(1 + x^2) - x"), variables = "x",
                  parameters = c("a", "b"), modelname = "g5_switch")

compile(steady, cross, enz, switch1, output = "guide5", cores = 2)
```

## Integration to steady state

Under `rootfunc = "equilibrate"`,
[`solveODE()`](https://dmodverse.github.io/cppDE/reference/solveODE.md)
terminates once every \\\|\mathrm{d}x_i/\mathrm{d}t\| \le
\mathtt{roottol}\\ \|x_i\| + \mathtt{abstol}\\; the criterion is also
applied to the sensitivities. The last element of `times` bounds the
integration time. The last row of the result is the steady state with
sensitivities.

``` r

outQ <- solveODE(steady, c(0, 1e4), parms, abstol = 1e-10, reltol = 1e-10, roottol = 1e-10)
n <- length(outQ$time)
outQ$time[n]
#> [1] 125.0591
outQ$variable[n, ]
#> A B 
#> 2 5
outQ$tangent[n, , ]
#>         sens
#> variable            A            B k0           k1  k2
#>        A 8.527872e-23 0.000000e+00  2 -4.00000e+00   0
#>        B 2.477571e-11 1.486542e-11  5  1.32137e-10 -25
```

The analytic values are \\\partial A/\partial k_0 = 1/k_1 = 2\\ and
\\\partial B/\partial k_2 = -k_0/k_2^2 = -25\\; the derivatives with
respect to the initial values vanish. A smaller `roottol` prolongs the
integration and reduces the residual in each derivative.

## Termination root

With an expression as `rootfunc`, the integration terminates at the
first zero crossing, here at the intersection of \\A\\ and \\B\\. The
output ends at the crossing time.

``` r

outX <- solveODE(cross, seq(0, 10, by = 0.1), parms)
tail(outX$time, 2)
#> [1] 3.100000 3.146761
tail(outX$variable, 1)
#>              A        B
#> [33,] 1.792658 1.792658
```

## Pseudo-transient continuation

[`ptc()`](https://dmodverse.github.io/cppDE/reference/ptc.md) solves
\\f(x, p) = 0\\ for the variables `solve`, paired with the outputs
`rows`, by pseudo-transient continuation: implicit Euler steps on \\\dot
x = f\\ far from the root and Newton steps near it
([methods](https://dmodverse.github.io/cppDE/articles/methods-ptc.md)).
The enzyme conserves \\E + ES\\ and \\S + ES + P\\, so the Jacobian is
singular and the steady state is determined by the totals. `C` contains
the conservation laws as rows, with columns named by the solved
variables, and `total` is the right-hand side of \\C x =
\mathtt{total}\\.

``` r

C <- rbind(Etot = c(E = 1, S = 0, ES = 1, P = 0),
           Stot = c(E = 0, S = 1, ES = 1, P = 1))
pe <- c(kon = 1, koff = 0.5, kcat = 0.3, kback = 0.1)
ss <- ptc(enz, x = c(E = 1, S = 1, ES = 1, P = 1), parms = pe, C = C, total = c(1, 10))
ss$x
#>         E         S        ES         P 
#> 0.1104686 6.4418745 0.8895314 2.6685941
c(converged = ss$converged, iterations = ss$iterations)
#>  converged iterations 
#>          1          9
ss$message
#> [1] "converged"
drop(C %*% ss$x)
#> Etot Stot 
#>    1   10
do.call(enz$func, c(as.list(ss$x), as.list(pe)))
#>                  E            S           ES             P
#> [1,] -3.379727e-16 1.287859e-14 3.379727e-16 -1.329308e-14
```

Variables outside `solve` are fixed at the values of `x`. With the
substrate clamped, the system is solved for the remaining variables
under the conservation law of the enzyme alone.

``` r

ptc(enz, x = c(E = 1, S = 2, ES = 1, P = 1), parms = pe, solve = c("E", "ES", "P"),
    C = rbind(Etot = c(E = 1, ES = 1, P = 0)), total = 1)$x
#>         E         S        ES         P 
#> 0.2857143 2.0000000 0.7142857 2.1428571
```

## Stability of the steady state

With `flow = TRUE` (default), the outputs are interpreted as the
right-hand side of an ODE and
[`ptc()`](https://dmodverse.github.io/cppDE/reference/ptc.md) returns a
stable steady state: the real part of every Jacobian eigenvalue on the
kernel of `C` is non-positive ([stability
test](https://dmodverse.github.io/cppDE/articles/methods-ptc.html#stability)).
From an unstable root the search continues along the unstable direction.
With `flow = FALSE` the outputs are treated as algebraic equations, and
any regular root is returned. The switch has a stable root on each side
of an unstable one, which is located near \\x = 0.41\\ for \\a = 0.05\\,
\\b = 2.5\\.

``` r

ps <- c(a = 0.05, b = 2.5)
sapply(c(0.40, 0.42), function(x0) c(
  start  = x0,
  flow   = ptc(switch1, x = c(x = x0), parms = ps)$x,
  noFlow = ptc(switch1, x = c(x = x0), parms = ps, flow = FALSE)$x))
#>                [,1]      [,2]
#> start    0.40000000 0.4200000
#> flow.x   0.05853728 2.0810098
#> noFlow.x 0.41045292 0.4104529

xs <- seq(0, 2.5, by = 0.01)
ggplot(data.frame(x = xs, f = switch1$func(x = xs, a = 0.05, b = 2.5)[, "x"]), aes(x, f)) +
  geom_hline(yintercept = 0, color = "grey60") +
  geom_line() +
  labs(y = "dx/dt")
```

![](guide-steady-states_files/figure-html/stability-1.png)

`controls = list(stability = FALSE)` accepts any root of the flow.
`stabilityTol` accepts a root whose leading eigenvalue does not exceed
this positive value, for example near a Hopf bifurcation.
`positive = TRUE` (default) restricts the solved variables to positive
values and requires positive start values.

``` r

ptc(switch1, x = c(x = 0.42), parms = ps, controls = list(stability = FALSE))$x
#>         x 
#> 0.4104529
```

## Tolerances of ptc()

`controls` of
[`ptc()`](https://dmodverse.github.io/cppDE/reference/ptc.md) configures
the iteration. `reltol` (default `1e-10`) bounds the residual of each
row relative to the turnover, the sum of the rates that cancel in it;
`maxit` bounds the number of iterations and `flowTol` the local error of
a pseudo-time step. After convergence, Newton steps reduce the distance
of each variable to the root to at most `reltol * (abs(x) + abstol)`.
The result depends only on the start values, the parameters and the
controls, so equal inputs yield the same root to the last digit.

``` r

sapply(c(1e-4, 1e-10), function(tol) {
  r <- ptc(enz, x = c(E = 1, S = 1, ES = 1, P = 1), parms = pe, C = C, total = c(1, 10),
           controls = list(reltol = tol))
  c(reltol = tol, iterations = r$iterations, deltaES = r$x[["ES"]] - ss$x[["ES"]])
})
#>                     [,1]  [,2]
#> reltol      1.000000e-04 1e-10
#> iterations  8.000000e+00 9e+00
#> deltaES    -5.534966e-09 0e+00
```

[`ptc()`](https://dmodverse.github.io/cppDE/reference/ptc.md) returns
the steady state without derivatives. dMod2 calls the same solver from
C++ for the steady states of `Pimpl()` and computes the sensitivities by
the implicit function theorem.

[← 4. Reverse
mode](https://dmodverse.github.io/cppDE/articles/guide-reverse.md) \|
[6. Batches of conditions
→](https://dmodverse.github.io/cppDE/articles/guide-batches.md)
