# cppDE

cppDE generates and compiles C++ solvers for systems of ordinary
differential equations specified in R. The solvers compute the solution
together with the first- and second-order derivatives with respect to
initial values and parameters, in forward or reverse mode.

## Features

- Integrators: variable-order BDF/NDF and Adams in Nordsieck form, a
  Rosenbrock method of order 4 and the Tsitouras 5(4) Runge-Kutta pair,
  with dense or sparse (KLU) linear algebra
- Forward sensitivities on dual numbers, gradients by a discrete adjoint
  at a cost independent of the parameter count, and exact Hessians
  forward over forward or forward over reverse
- Time- and root-triggered events, switches and sliding, forcings, with
  sensitivities propagated across every jump
- Jacobians and derivative contractions by automatic differentiation on
  an expression graph, emitted as straight-line C++
- Integration of the same models by SUNDIALS CVODES with
  [`cvode()`](https://dmodverse.github.io/cppDE/reference/cvode.md),
  compiled algebraic functions with
  [`cppFUN()`](https://dmodverse.github.io/cppDE/reference/cppFUN.md),
  and parallel solution of batches of conditions

## Where to go next

- [Guide](https://dmodverse.github.io/cppDE/articles/guide-model.md):
  model definition, events, sensitivities, steady states, batches,
  algebraic functions and the CVODES backend
- [Installation and optional
  libraries](https://dmodverse.github.io/cppDE/articles/installation.md):
  system requirements, SUNDIALS, KLU and OpenMP, and the diagnosis of
  failures
- [Methods](https://dmodverse.github.io/cppDE/articles/methods-overview.md):
  the numerical methods of the generated code
- Examples: [sensitivities across events, checked
  symbolically](https://dmodverse.github.io/cppDE/articles/saltation.md),
  and [fitting magnetization
  dynamics](https://dmodverse.github.io/cppDE/articles/fitCoPt.md)
- [Benchmarks](https://dmodverse.github.io/cppDE/articles/benchmarks.md):
  comparison of the native integrators with SUNDIALS CVODES
- [dMod2](https://dmodverse.github.io/dMod2/) is a modeling framework
  based on cppDE. It provides observation functions, parameter
  transformations, objective functions, optimizers and profile
  likelihoods.
