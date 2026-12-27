# Fitting magnetization dynamics

A Landau-Lifshitz-Gilbert model is fitted to the pump-probe measurements
of Zhang et al. [\[1\]](#ref-zhang2025ultrafast) with
[`cppODE()`](https://dmodverse.github.io/cppDE/reference/cppODE.md) and
a Gauss-Newton optimizer written in R. The Jacobian of the residuals is
computed from the sensitivities of the solver by the chain rule. The
optimizer, the noise model and the profile computation are implemented
in
[`fitCoPt/fitTools.R`](https://github.com/dModverse/cppDE/blob/master/vignettes/articles/fitCoPt/fitTools.R).

``` r

library(cppDE)
library(ggplot2)

source("fitCoPt/fitTools.R")
cores <- if (.Platform$OS.type == "windows") 1L else min(10L, parallel::detectCores())
```

## Data

An 80 fs laser pulse heats the film \[Co (0.5 nm) / Pt (0.9 nm)\]₅ in a
field of 1 to 3 T, about 30 degrees from the normal. The anomalous Hall
signal rises within 0.5 ps, recovers within picoseconds and precesses at
40 to 100 GHz. The data are those of Fig. 3 of Zhang et al., CC BY 4.0,
[doi:10.5281/zenodo.17333041](https://doi.org/10.5281/zenodo.17333041);
see `inst/COPYRIGHTS`.

``` r

raw    <- read.csv(system.file("extdata", "zhang2025_precession.csv",
                               package = "cppDE"))
fields <- sort(unique(raw$field_kOe))

# The model does not describe the first picosecond, the demagnetization.
obs <- lapply(split(raw, raw$field_kOe), function(tr) tr[tr$time_ps >= 1, ])
```

## Model

The magnetization direction \\\mathbf m\\, \\\|\mathbf m\| = 1\\,
satisfies the Landau-Lifshitz-Gilbert equation in Landau-Lifshitz form

\\ \dot{\mathbf m} = -\frac{\gamma}{1+\alpha^2} \left\[\mathbf
m\times\mathbf h + \alpha\\\mathbf m\times(\mathbf m\times\mathbf
h)\right\], \qquad \gamma = \frac{g\\\mu_B}{\hbar}, \\

with Gilbert damping \\\alpha\\ and g-factor \\g\\. The effective field
is the applied field, tilted by \\\phi\\ from the normal \\\hat{\mathbf
z}\\, plus the anisotropy field \\H_a\\:

\\ \mathbf h = H\\(\sin\phi,\\0,\\\cos\phi) + H_a\\\bigl(1 -
k(t)\bigr)\\m_z\\\hat{\mathbf z}. \\

Heating reduces \\H_a\\ by \\k(t) = K\\\kappa(t)\\, \\\kappa(0) = 1\\,
\\\dot\kappa = -\kappa/\tau_K\\. Before the pump, \\\mathbf m\\ rests at
the zero-torque direction \\\mathbf m_0 = (\sin\theta_0, 0,
\cos\theta_0)\\,

\\ H\sin(\theta_0-\phi) + H_a\sin\theta_0\cos\theta_0 = 0 , \\

with \\\mathbf h(\mathbf m_0) = \lambda\\\mathbf m_0\\, \\\lambda =
H\cos(\theta_0-\phi) + H_a\cos^2\theta_0\\. The reduction of \\H_a\\
shifts the equilibrium, and \\\mathbf m\\ precesses about it while
\\H_a\\ recovers.

The states are \\\boldsymbol\xi = (\mathbf m - \mathbf m_0)/K\\ and
\\\kappa\\. In these variables, the right-hand side is a polynomial in
\\K\\ and avoids the cancellation in \\m_z - m\_{z0}\\ at small
amplitudes.

``` r

muB <- 8.794e-5                      # mu_B / hbar in rad / (ps mT)

a   <- "(10^log10Alpha)"                                  # positive parameters as log10
g   <- sprintf("(%g*10^log10G/(1 + %s^2))", muB, a)
xm  <- "(xi_x*sin(th) + xi_z*cos(th))"                  # xi . m0
xx  <- "(xi_x^2 + xi_y^2 + xi_z^2)"                     # xi . xi
eta <- "(10^log10Ha*(xi_z - kap*(cos(th) + K*xi_z)))"   # (h - lam m0) / K, z
a1  <- sprintf("(lam*%s + %s*cos(th))", xm, eta)
a2  <- sprintf("(%s*xi_z)", eta)
b1  <- sprintf("(2*%s)", xm)
b2  <- xx

# m x h / K
cx <- sprintf("(lam*xi_y*cos(th) + K*%s*xi_y)", eta)
cy <- sprintf("(lam*(xi_z*sin(th) - xi_x*cos(th)) - %s*sin(th) - K*%s*xi_x)",
              eta, eta)
cz <- "(-lam*xi_y*sin(th))"

# (m (m.h) - h (m.m)) / K
dx <- sprintf(paste0("(lam*xi_x + sin(th)*%s - lam*sin(th)*%s",
                     " + K*(xi_x*%s + sin(th)*%s - lam*sin(th)*%s)",
                     " + K^2*xi_x*%s)"),
              a1, b1, a1, a2, b2, a2)
dy <- sprintf("(lam*xi_y + K*xi_y*%s + K^2*xi_y*%s)", a1, a2)
dz <- sprintf(paste0("(lam*xi_z + cos(th)*%s - %s - lam*cos(th)*%s",
                     " + K*(xi_z*%s + cos(th)*%s - %s*%s - lam*cos(th)*%s)",
                     " + K^2*(xi_z*%s - %s*%s))"),
              a1, eta, b1, a1, a2, eta, b1, b2, a2, eta, b2)

llg <- c(
  xi_x = sprintf("-%s*(%s + %s*%s)", g, cx, a, dx),
  xi_y = sprintf("-%s*(%s + %s*%s)", g, cy, a, dy),
  xi_z = sprintf("-%s*(%s + %s*%s)", g, cz, a, dz),
  kap  = "-kap*10^(-log10TauK)"
)

# Initial states xi = 0 and kappa = 1 are not estimated. H and phi enter only
# through th and lam.
model <- cppODE(llg, fixed = c("xi_x", "xi_y", "xi_z", "kap"),
                modelname = "copt_precession", method = "bdf", deriv = TRUE)
```

## Observation and noise model

The signal is proportional to the out-of-plane magnetization. Two
exponentials per trace describe the recovery from the demagnetization:

\\ y(t) = A_1 e^{-t/\tau_1} + A_2 e^{-t/\tau_2} + S\\\bigl\[m\_{z0} -
m_z(t)\bigr\] = A_1 e^{-t/\tau_1} + A_2 e^{-t/\tau_2} - S\\K\\\xi_z(t).
\\

| parameter  | meaning                      | start values     |
|:-----------|:-----------------------------|:-----------------|
| \\\alpha\\ | Gilbert damping              | 0.005 to 1       |
| \\g\\      | g-factor                     | 1.5 to 3         |
| \\H_a\\    | anisotropy field             | 100 to 5000 mT   |
| \\\tau_K\\ | recovery time of \\H_a\\     | 2 to 500 ps      |
| \\S\\      | signal per change of \\m_z\\ | 0.1 to 50        |
| \\K\\      | relative drop of \\H_a\\     | 0.01 to 0.9      |
| \\\phi\\   | field angle                  | 10 to 60 degrees |

These parameters are shared by all fields, whereas the background and
the noise level \\\sigma\\ are specific to each trace. Since
\\\theta_0\\ and \\\lambda\\ depend on \\H_a\\ and \\\phi\\,
`equilibrium()` also computes their derivatives by the implicit function
theorem.

The noise is correlated over about five samples and is modeled as a
moving average of order five [\[2\]](#ref-box2015time), too short to
absorb the precession. The residuals are the whitened, independent
innovations \\\eta_t/\sigma\\, with \\\log\sigma\\ as an additional
residual.

``` r

equilibrium <- function(Ha, H, phi) {
  torque <- function(th) H * sin(th - phi) + Ha * sin(th) * cos(th)
  th     <- uniroot(torque, c(0, phi), tol = 1e-12 * phi)$root
  sc     <- sin(th) * cos(th)
  den    <- H * cos(th - phi) + Ha * cos(2 * th)
  thHa   <- -sc / den
  thPhi  <- H * cos(th - phi) / den
  list(theta = th,
       lam   = H * cos(th - phi) + Ha * cos(th)^2,
       dHa   = c(th = thHa,  lam = cos(th)^2 - Ha * sc * thHa),
       dPhi  = c(th = thPhi, lam = H * sin(th - phi) - Ha * sc * thPhi))
}

physics   <- c("log10Alpha", "log10G", "log10Ha", "log10TauK", "log10S",
               "logit10K", "logit10Phi")
kernel    <- paste0("w", 1:5)
bgNames   <- function(f) paste0(c("log10A1_", "log10Tau1_", "log10A2_",
                                  "log10Tau2_"), f)
sigmaName <- function(f) paste0("logSigma_", f)
ln10      <- log(10)

traceSignal <- function(p, k, tt) {
  H   <- 100 * fields[k]
  bn  <- bgNames(fields[k])
  K   <- toNatural("logit10K", p[["logit10K"]])
  S   <- 10^p[["log10S"]]
  Ha  <- 10^p[["log10Ha"]]
  u   <- toNatural("logit10Phi", p[["logit10Phi"]])
  phi <- pi / 2 * u                          # between 0 and 90 degrees
  eqm <- equilibrium(Ha, H, phi)
  pars <- c(xi_x = 0, xi_y = 0, xi_z = 0, kap = 1, K = K, th = eqm$theta,
            lam = eqm$lam, p[c("log10Alpha", "log10G", "log10Ha", "log10TauK")])
  sol <- tryCatch(solveODE(model, c(0, tt), pars, abstol = 1e-9, reltol = 1e-9),
                  error = function(e) NULL)
  if (is.null(sol)) return(NULL)

  xi      <- sol$variable[-1, "xi_z"]
  dxi     <- sol$tangent[-1, "xi_z", , drop = TRUE]
  viaRest <- function(d) dxi[, "th"] * d[["th"]] + dxi[, "lam"] * d[["lam"]]
  prec    <- -S * K * xi
  T1 <- 10^p[[bn[2]]]
  T2 <- 10^p[[bn[4]]]
  e1 <- 10^p[[bn[1]]] * exp(-tt / T1)
  e2 <- 10^p[[bn[3]]] * exp(-tt / T2)

  J <- matrix(0, length(tt), length(p), dimnames = list(NULL, names(p)))
  J[, "log10Alpha"] <- -S * K * dxi[, "log10Alpha"]
  J[, "log10G"]     <- -S * K * dxi[, "log10G"]
  J[, "log10Ha"]    <- -S * K * (dxi[, "log10Ha"] + ln10 * Ha * viaRest(eqm$dHa))
  J[, "log10TauK"]  <- -S * K * dxi[, "log10TauK"]
  J[, "log10S"]     <-  ln10 * prec
  J[, "logit10K"]   <- -S * (xi + K * dxi[, "K"]) * ln10 * K * (1 - K)
  J[, "logit10Phi"] <- -S * K * viaRest(eqm$dPhi) * pi / 2 * ln10 * u * (1 - u)
  J[, bn[1]] <- ln10 * e1
  J[, bn[2]] <- ln10 * e1 * tt / T1
  J[, bn[3]] <- ln10 * e2
  J[, bn[4]] <- ln10 * e2 * tt / T2
  list(y = e1 + e2 + prec, J = J)
}

likelihood <- function(p) {               # innovations: the whitened residuals
  r <- J <- innovations <- vector("list", length(fields))
  for (k in seq_along(fields)) {
    part <- traceSignal(p, k, obs[[k]]$time_ps)
    if (is.null(part)) return(NULL)
    sn <- sigmaName(fields[k])
    z  <- maResiduals(part$y - obs[[k]]$signal, part$J, p[[sn]], p[kernel])
    if (is.null(z)) return(NULL)
    z$J[, sn]     <- z$dSigma
    z$J[, kernel] <- z$dW
    r[[k]] <- z$r
    J[[k]] <- z$J
    innovations[[k]] <- z$r[seq_along(part$y)]
  }
  list(r = unlist(r), J = do.call(rbind, J),
       innovations = setNames(innovations, paste(fields, "kOe")))
}

priorSd   <- 3
prior     <- c(log10Alpha = -1, log10G = log10(2), log10Ha = 3,
               log10TauK = log10(30), log10S = 0, logit10K = 0,
               logit10Phi = log10(0.5))
residuals <- withPrior(likelihood, prior, priorSd)
```

## Multi-start fit

The fit consists of 100 random starts of a Gauss-Newton trust region
method. Positive parameters are estimated as \\\log\_{10}\\, the
fractions \\K\\ and \\\phi/90^\circ\\ as
\\\log\_{10}\bigl(x/(1-x)\bigr)\\. The seven shared parameters of the
table have a Gaussian prior with a standard deviation of three decades.

``` r

ms <- multistart(residuals, starts, cores)
```

``` r

fit <- ms$best
nObs <- sum(sapply(obs, nrow))
# maResiduals() adds 100 per observation to keep the residual of log(sigma) real.
waterfall <- data.frame(start = order(ms$value), objective = sort(ms$value) - 100 * nObs)
waterfall$status <- ms$status[waterfall$start]

ggplot(waterfall, aes(seq_along(objective), objective, color = status)) +
  geom_point() +
  labs(x = "Fit rank", y = "Objective value", color = NULL)
```

![Final objective of the 100 fits, sorted: minus two log-likelihood plus
prior, up to the constant \$n\log
2\pi\$.](fitCoPt_files/figure-html/waterfall-1.png)

Final objective of the 100 fits, sorted: minus two log-likelihood plus
prior, up to the constant \\n\log 2\pi\\.

58 of the 100 starts reach the best optimum.

## Fit and residuals

``` r

fitted <- do.call(rbind, lapply(seq_along(fields), function(k) {
  tt <- seq(1, max(obs[[k]]$time_ps), length.out = 400)
  data.frame(field_kOe = fields[k], time_ps = tt,
             signal = traceSignal(fit$par, k, tt)$y)
}))
kOe <- as_labeller(function(x) paste(x, "kOe"))

ggplot(raw, aes(time_ps, signal)) +
  geom_point(size = 0.8, color = "gray50") +
  geom_line(data = fitted, color = "#C5000B", linewidth = 0.7) +
  scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 0.005, base = 10),
                     breaks = c(-0.01, 0, 0.01, 0.1, 1)) +
  scale_x_continuous(breaks = c(0, 30, 60)) +
  facet_wrap(~field_kOe, ncol = 4, labeller = kOe) +
  labs(x = "pump-probe delay [ps]", y = "normalized Hall signal") +
  theme(aspect.ratio = 1)
```

![Measured traces (points) and fit (line), on a scale linear near zero
and logarithmic above.](fitCoPt_files/figure-html/fit-1.png)

Measured traces (points) and fit (line), on a scale linear near zero and
logarithmic above.

![Innovations \$\eta_t/\sigma\$ of the fit; gray lines at \$\pm
2\$.](fitCoPt_files/figure-html/residuals-1.png)

Innovations \\\eta_t/\sigma\\ of the fit; gray lines at \\\pm 2\\.

The largest residuals occur at the first samples of each trace. The
Ljung-Box test [\[3\]](#ref-ljung1978measure) detects no remaining
correlation at the 5 percent level:

``` r

signif(residualCheck(likelihood(fit$par)$innovations), 3)[, c("n", "LjungBox", "p")]
#>          n LjungBox      p
#> 10 kOe 286    17.40 0.0654
#> 14 kOe 215     9.44 0.4910
#> 15 kOe 215     8.08 0.6210
#> 20 kOe 215     4.09 0.9430
#> 25 kOe 215     4.72 0.9090
#> 28 kOe 215    10.40 0.4030
#> 30 kOe 215    11.40 0.3270
```

## Profile likelihood

The prior is centered on the best fit, and the standard deviation is
increased to 10 decades.

``` r

priorSd   <- 10
prior[]   <- fit$par[names(prior)]
residuals <- withPrior(likelihood, prior, priorSd)
wide      <- gaussNewton(residuals, fit$par)
```

``` r

# at most 100 steps and 4 decades on each side of the best fit
prof <- profiles(residuals, wide$par, which = physics, range = 4,
                 maxSteps = 100, cores = cores)
```

The 95 percent intervals are computed from the data part of the
profiles:

``` r

labels <- c(log10Alpha = "alpha", log10G = "g", log10Ha = "Ha [mT]",
            log10TauK = "tauK [ps]", log10S = "S", logit10K = "K",
            logit10Phi = "phi / 90 deg")
estimates <- setNames(natural(fit$par[physics]), labels[physics])
signif(cbind(estimate = estimates, profileIntervals(prof)), 3)
#>              estimate    lower   upper
#> alpha          0.0941   0.0773   0.114
#> g              2.1100   2.0500   2.190
#> Ha [mT]      414.0000 353.0000 527.000
#> tauK [ps]     39.1000  32.7000  46.800
#> S            329.0000  12.5000     Inf
#> K              0.0198   0.0000   0.150
#> phi / 90 deg   0.1350   0.0000   0.419
```

![Profile likelihood, data and prior part. Dashed gray: 95 percent
threshold; dot: best fit.](fitCoPt_files/figure-html/profile-plot-1.png)

Profile likelihood, data and prior part. Dashed gray: 95 percent
threshold; dot: best fit.

The data determine \\\alpha\\, \\g\\, \\H_a\\ and \\\tau_K\\. At small
amplitudes, \\S\\, \\K\\ and \\\phi\\ enter to first order as a product.
Each of them is bounded on one side only, and the estimate is a single
point on a flat direction, selected by the prior.

## Precession frequencies

The small-angle (Smit-Beljers) frequency of the fitted parameters agrees
within 5 percent with the frequencies reported in the paper, which were
obtained from damped-sine fits of the single traces:

``` r

fmr <- function(H, Ha, alpha, g, phi) {
  th <- equilibrium(Ha, H, phi)$theta
  w  <- g * muB * sqrt((H * cos(th - phi) + Ha * cos(2 * th)) * H * sin(phi) / sin(th))
  1000 * w / (2 * pi * (1 + alpha^2))
}
paper <- read.csv(system.file("extdata", "zhang2025_frequencies.csv",
                              package = "cppDE"))
paper$model_GHz <- sapply(100 * paper$field_kOe, fmr,
                          Ha    = estimates[["Ha [mT]"]],
                          alpha = estimates[["alpha"]],
                          g     = estimates[["g"]],
                          phi   = pi / 2 * estimates[["phi / 90 deg"]])
paper
#>   field_kOe frequency_GHz model_GHz
#> 1        10        39.494  40.85750
#> 2        14        53.890  52.47403
#> 3        15        53.866  55.38219
#> 4        20        70.713  69.93806
#> 5        25        86.335  84.51017
#> 6        28        97.438  93.25826
#> 7        30       102.080  99.09177
```

## References

\[1\]

Z. Zhang, Y. Shiota, S. Karube, Y. Watanabe, T. Ono, and H. Hirori,
“Ultrafast modulation of the anomalous hall conductivity by coherent
magnetization precession in Co-Pt thin films,” *Physical Review
Applied*, vol. 24, no. 4, p. 044079, 2025, doi:
[10.1103/4p39-gyrd](https://doi.org/10.1103/4p39-gyrd).

\[2\]

G. E. P. Box, G. M. Jenkins, G. C. Reinsel, and G. M. Ljung, *Time
series analysis: Forecasting and control*, 5th ed. Hoboken, NJ: Wiley,
2015.

\[3\]

G. M. Ljung and G. E. P. Box, “On a measure of lack of fit in time
series models,” *Biometrika*, vol. 65, no. 2, pp. 297–303, 1978, doi:
[10.1093/biomet/65.2.297](https://doi.org/10.1093/biomet/65.2.297).
