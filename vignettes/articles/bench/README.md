# Benchmark run `20261202-130923_full_cluster_c1_nosens-sens1-sens2`

cppDE against SUNDIALS CVODE(S). 1080 rows, 0 failed cells.

## Result

| mode | solver | time vs CVODE | rhs-evals vs CVODE | cells | problems |
|---|---|---:|---:|---:|---:|
| without sensitivities | cppDE_ndf | **1.13×** | 0.94× | 129 | 43 |
| with 1st-order sensitivities | cppDE_ndf | **1.51×** | 0.10× | 126 | 42 |

## Dense vs sparse LU

17 model(s) run a second and third time with the linear solver pinned, next to the auto-detected head-to-head.
Gain > 1 means the sparse path was faster; `chose` is what
auto-detection picked, so a gain > 1 next to `dense` is a
mis-detection.

| problem | states | backend | mode | chose | gain |
|---|---:|---|---|---|---:|
| Elowitz_Nature2000 | 8 | cppde | without sensitivities | sparse | **1.03×** |
| Elowitz_Nature2000 | 8 | cppde | with 1st-order sensitivities | sparse | **0.98×** |
| Elowitz_Nature2000 | 8 | cvode | without sensitivities | sparse | **1.08×** |
| Elowitz_Nature2000 | 8 | cvode | with 1st-order sensitivities | sparse | **1.12×** |
| Oliveira_NatCommun2021 | 10 | cppde | without sensitivities | sparse | **1.00×** |
| Oliveira_NatCommun2021 | 10 | cppde | with 1st-order sensitivities | sparse | **1.02×** |
| Oliveira_NatCommun2021 | 10 | cvode | without sensitivities | sparse | **1.05×** |
| Oliveira_NatCommun2021 | 10 | cvode | with 1st-order sensitivities | sparse | **1.12×** |
| Raia_CancerResearch2011 | 14 | cppde | without sensitivities | sparse | **1.06×** |
| Raia_CancerResearch2011 | 14 | cppde | with 1st-order sensitivities | sparse | **1.16×** |
| Raia_CancerResearch2011 | 14 | cvode | without sensitivities | sparse | **1.15×** |
| Raia_CancerResearch2011 | 14 | cvode | with 1st-order sensitivities | sparse | **1.21×** |
| Pollution | 20 | cppde | without sensitivities | sparse | **1.05×** |
| Pollution | 20 | cppde | with 1st-order sensitivities | sparse | **1.39×** |
| Pollution | 20 | cvode | without sensitivities | sparse | **1.30×** |
| Pollution | 20 | cvode | with 1st-order sensitivities | sparse | **1.26×** |
| Raimundez_PCB2020 | 22 | cppde | without sensitivities | sparse | **1.19×** |
| Raimundez_PCB2020 | 22 | cppde | with 1st-order sensitivities | sparse | **1.21×** |
| Raimundez_PCB2020 | 22 | cvode | without sensitivities | sparse | **1.30×** |
| Raimundez_PCB2020 | 22 | cvode | with 1st-order sensitivities | sparse | **1.24×** |
| Bachmann_MSB2011 | 25 | cppde | without sensitivities | sparse | **1.12×** |
| Bachmann_MSB2011 | 25 | cppde | with 1st-order sensitivities | sparse | **1.40×** |
| Bachmann_MSB2011 | 25 | cvode | without sensitivities | sparse | **1.53×** |
| Bachmann_MSB2011 | 25 | cvode | with 1st-order sensitivities | sparse | **1.33×** |
| Isensee_JCB2018 | 25 | cppde | without sensitivities | sparse | **0.97×** |
| Isensee_JCB2018 | 25 | cppde | with 1st-order sensitivities | sparse | **0.92×** |
| Isensee_JCB2018 | 25 | cvode | without sensitivities | sparse | **1.31×** |
| Isensee_JCB2018 | 25 | cvode | with 1st-order sensitivities | sparse | **1.27×** |
| Lucarelli_CellSystems2018 | 33 | cppde | without sensitivities | sparse | **0.92×** |
| Lucarelli_CellSystems2018 | 33 | cppde | with 1st-order sensitivities | sparse | **1.10×** |
| Lucarelli_CellSystems2018 | 33 | cvode | without sensitivities | sparse | **1.67×** |
| Lucarelli_CellSystems2018 | 33 | cvode | with 1st-order sensitivities | sparse | **1.41×** |
| Laske_PLOSComputBiol2019 | 34 | cppde | without sensitivities | sparse | **1.18×** |
| Laske_PLOSComputBiol2019 | 34 | cppde | with 1st-order sensitivities | sparse | **1.39×** |
| Laske_PLOSComputBiol2019 | 34 | cvode | without sensitivities | sparse | **2.03×** |
| Laske_PLOSComputBiol2019 | 34 | cvode | with 1st-order sensitivities | sparse | **1.51×** |
| Alkan_SciSignal2018 | 36 | cppde | without sensitivities | sparse | **0.89×** |
| Alkan_SciSignal2018 | 36 | cppde | with 1st-order sensitivities | sparse | **1.09×** |
| Alkan_SciSignal2018 | 36 | cvode | without sensitivities | sparse | **1.33×** |
| Alkan_SciSignal2018 | 36 | cvode | with 1st-order sensitivities | sparse | **1.29×** |
| Brusselator1D_N24 | 48 | cppde | without sensitivities | sparse | **1.70×** |
| Brusselator1D_N24 | 48 | cppde | with 1st-order sensitivities | sparse | **1.70×** |
| Brusselator1D_N24 | 48 | cvode | without sensitivities | sparse | **1.94×** |
| Brusselator1D_N24 | 48 | cvode | with 1st-order sensitivities | sparse | **1.59×** |
| FitzHughNagumo_N24 | 48 | cppde | without sensitivities | sparse | **1.84×** |
| FitzHughNagumo_N24 | 48 | cppde | with 1st-order sensitivities | sparse | **2.04×** |
| FitzHughNagumo_N24 | 48 | cvode | without sensitivities | sparse | **1.92×** |
| FitzHughNagumo_N24 | 48 | cvode | with 1st-order sensitivities | sparse | **1.38×** |
| Giordano_Nature2020 | 51 | cppde | without sensitivities | sparse | **1.62×** |
| Giordano_Nature2020 | 51 | cppde | with 1st-order sensitivities | sparse | **1.43×** |
| Giordano_Nature2020 | 51 | cvode | without sensitivities | sparse | **3.02×** |
| Giordano_Nature2020 | 51 | cvode | with 1st-order sensitivities | sparse | **1.68×** |
| Lang_PLOSComputBiol2024 | 124 | cppde | without sensitivities | sparse | **3.40×** |
| Lang_PLOSComputBiol2024 | 124 | cppde | with 1st-order sensitivities | sparse | **3.10×** |
| Lang_PLOSComputBiol2024 | 124 | cvode | without sensitivities | sparse | **3.74×** |
| Lang_PLOSComputBiol2024 | 124 | cvode | with 1st-order sensitivities | sparse | **2.80×** |
| Brusselator1D_N64 | 128 | cppde | without sensitivities | sparse | **4.65×** |
| Brusselator1D_N64 | 128 | cppde | with 1st-order sensitivities | sparse | **3.04×** |
| Brusselator1D_N64 | 128 | cvode | without sensitivities | sparse | **4.85×** |
| Brusselator1D_N64 | 128 | cvode | with 1st-order sensitivities | sparse | **2.65×** |
| FitzHughNagumo_N64 | 128 | cppde | without sensitivities | sparse | **4.20×** |
| FitzHughNagumo_N64 | 128 | cppde | with 1st-order sensitivities | sparse | **2.88×** |
| FitzHughNagumo_N64 | 128 | cvode | without sensitivities | sparse | **4.51×** |
| FitzHughNagumo_N64 | 128 | cvode | with 1st-order sensitivities | sparse | **1.90×** |
| Chen_MSB2009 | 504 | cppde | without sensitivities | sparse | **7.93×** |
| Chen_MSB2009 | 504 | cppde | with 1st-order sensitivities | sparse | **6.80×** |
| Chen_MSB2009 | 504 | cvode | without sensitivities | sparse | **8.12×** |

**Second order**: the Hessian of the summed outputs, cppDE only;
CVODES has no second-order sensitivities, so this is a cost, not a comparison:

| problem | mode | M | plain [ms] | Hessian [ms] | factor |
|---|---|---:|---:|---:|---:|
| Armistead_CellDeathDis2024 | forward-forward | 10 | 0.27 | 6.2 | 23× |
| Armistead_CellDeathDis2024 | forward-reverse | 10 | 0.27 | 1.7 | 6× |
| Bachmann_MSB2011 | forward-reverse | 27 | 0.59 | 80.0 | 137× |
| Beer_MolBioSystems2014 | forward-forward | 6 | 0.44 | 5.0 | 11× |
| Beer_MolBioSystems2014 | forward-reverse | 6 | 0.44 | 3.9 | 9× |
| Bertozzi_PNAS2020 | forward-forward | 3 | 0.20 | 0.3 | 1× |
| Bertozzi_PNAS2020 | forward-reverse | 3 | 0.20 | 0.3 | 2× |
| Blasi_CellSystems2016 | forward-reverse | 8 | 0.44 | 5.2 | 12× |
| Boehm_JProteomeRes2014 | forward-forward | 6 | 0.49 | 11.8 | 24× |
| Boehm_JProteomeRes2014 | forward-reverse | 6 | 0.49 | 6.5 | 13× |
| Borghans_BiophysChem1997 | forward-forward | 10 | 1.59 | 350.0 | 221× |
| Borghans_BiophysChem1997 | forward-reverse | 10 | 1.59 | 96.5 | 61× |
| Brannmark_JBC2010 | forward-forward | 10 | 0.52 | 63.5 | 122× |
| Brannmark_JBC2010 | forward-reverse | 10 | 0.52 | 9.2 | 18× |
| Bruno_JExpBot2016 | forward-forward | 7 | 0.20 | 1.7 | 8× |
| Bruno_JExpBot2016 | forward-reverse | 7 | 0.20 | 0.7 | 4× |
| Crauste_CellSystems2017 | forward-forward | 10 | 0.44 | 82.5 | 187× |
| Crauste_CellSystems2017 | forward-reverse | 10 | 0.44 | 16.1 | 37× |
| E5 | forward-forward | 3 | 1.18 | 17.4 | 15× |
| Elowitz_Nature2000 | forward-forward | 10 | 0.97 | 211.5 | 217× |
| Elowitz_Nature2000 | forward-reverse | 10 | 0.97 | 49.4 | 51× |
| Fiedler_BMCSystBiol2016 | forward-forward | 10 | 0.30 | 29.7 | 98× |
| Fiedler_BMCSystBiol2016 | forward-reverse | 10 | 0.30 | 4.9 | 16× |
| Fujita_SciSignal2010 | forward-forward | 10 | 0.33 | 43.9 | 131× |
| Fujita_SciSignal2010 | forward-reverse | 10 | 0.33 | 8.2 | 25× |
| HIRES | forward-forward | 2 | 0.55 | 5.0 | 9× |
| HIRES | forward-reverse | 2 | 0.55 | 6.0 | 11× |
| Isensee_JCB2018 | forward-reverse | 32 | 0.36 | 31.2 | 88× |
| Liu_IFACPapersOnLine2025 | forward-forward | 7 | 0.28 | 4.2 | 15× |
| Liu_IFACPapersOnLine2025 | forward-reverse | 7 | 0.28 | 1.7 | 6× |
| Okuonghae_ChaosSolitonsFractals2020 | forward-forward | 10 | 0.27 | 21.0 | 77× |
| Okuonghae_ChaosSolitonsFractals2020 | forward-reverse | 10 | 0.27 | 3.7 | 13× |
| Oliveira_NatCommun2021 | forward-forward | 10 | 0.35 | 11.4 | 32× |
| Oliveira_NatCommun2021 | forward-reverse | 10 | 0.35 | 4.7 | 13× |
| OREGO | forward-forward | 3 | 1.29 | 20.9 | 16× |
| OREGO | forward-reverse | 3 | 1.29 | 25.3 | 20× |
| Perelson_Science1996 | forward-forward | 2 | 0.28 | 1.2 | 4× |
| Perelson_Science1996 | forward-reverse | 2 | 0.28 | 1.2 | 4× |
| Pollution | forward-reverse | 25 | 0.48 | 34.3 | 71× |
| Rahman_MBS2016 | forward-forward | 9 | 0.29 | 36.5 | 126× |
| Rahman_MBS2016 | forward-reverse | 9 | 0.29 | 5.7 | 20× |
| Raia_CancerResearch2011 | forward-reverse | 18 | 0.62 | 48.0 | 77× |
| Raimundez_PCB2020 | forward-reverse | 32 | 0.46 | 45.6 | 99× |
| Robertson | forward-forward | 3 | 0.57 | 4.7 | 8× |
| Robertson | forward-reverse | 3 | 0.57 | 6.3 | 11× |
| Schwen_PONE2014 | forward-reverse | 13 | 0.43 | 11.7 | 27× |
| Sneyd_PNAS2002 | forward-forward | 10 | 0.35 | 80.0 | 231× |
| Sneyd_PNAS2002 | forward-reverse | 10 | 0.35 | 9.6 | 28× |
| VanDerPol_mu1000 | forward-forward | 1 | 1.13 | 5.1 | 4× |
| VanDerPol_mu1000 | forward-reverse | 1 | 1.13 | 9.3 | 8× |
| Weber_BMC2015 | forward-forward | 10 | 0.46 | 159.0 | 346× |
| Weber_BMC2015 | forward-reverse | 10 | 0.46 | 28.5 | 62× |
| Zhao_QuantBiol2020 | forward-forward | 10 | 0.37 | 19.0 | 51× |
| Zhao_QuantBiol2020 | forward-reverse | 10 | 0.37 | 2.1 | 6× |
| Zheng_PNAS2012 | forward-reverse | 32 | 0.40 | 19.1 | 48× |

## Configuration

| | |
|---|---|
| tier | full |
| modes | nosens,sens1,sens2 |
| cores | 1 (serial) |
| repetitions | 5 |
| date | 2026-12-02 13:10:07 |

Full options: `jobname=cppde_bench_1202 machine=helix partition=cpu-single jobscript=/home/sb1335/dModverse/cppDE/.claude/worktrees/blas-threads/benchmarks/results/.jobs/helix-python.sh cores=1 bench-cores=1 mem-per-core=8 walltime=01:00:00 shards=118 split=cell tier=full modes=nosens,sens1,sens2 conditions=1 max-states=520 max-sens=32 max-sens2=10 max-sens2-fr=32 max-states-sens2=30 max-states-ff=10 reverse-from=120 models= tol=default nrep=5 min-time=0.25 sparse-sweep=TRUE max-density=0.25 min-sweep-states=8 compile-slots=1 max-compile-gb=8 max-worker-gb= outdir=/home/sb1335/dModverse/cppDE/.claude/worktrees/blas-threads/benchmarks/results petab-root=/home/sb1335/dModverse/cppDE/.claude/worktrees/blas-threads/benchmarks/cache/petab/problems libs=/gpfs/bwfor/home/fr/fr_fr/fr_sb1335/R/lib-bench python=/home/fr/fr_fr/fr_sb1335/venvs/cppde-bench/bin/python`

## Problems

| problem | source | states | params | sens | conditions | out |
|---|---|---:|---:|---:|---:|---:|
| VanDerPol_mu1000 | classic | 2 | 1 | 1 | 1 | 500 |
| Bertozzi_PNAS2020 | petab | 3 | 5 | 3 | 1 | 33 |
| Borghans_BiophysChem1997 | petab | 3 | 22 | 20 | 1 | 112 |
| OREGO | classic | 3 | 3 | 3 | 1 | 400 |
| Robertson | classic | 3 | 3 | 3 | 1 | 201 |
| Armistead_CellDeathDis2024 | petab | 4 | 12 | 10 | 1 | 25 |
| E5 | classic | 4 | 4 | 3 | 1 | 201 |
| Perelson_Science1996 | petab | 4 | 6 | 2 | 1 | 39 |
| Zhao_QuantBiol2020 | petab | 4 | 33 | 21 | 1 | 37 |
| Beer_MolBioSystems2014 | petab | 5 | 8 | 6 | 1 | 714 |
| Crauste_CellSystems2017 | petab | 5 | 13 | 12 | 1 | 31 |
| Fiedler_BMCSystBiol2016 | petab | 6 | 18 | 12 | 1 | 30 |
| Sneyd_PNAS2002 | petab | 6 | 17 | 14 | 1 | 37 |
| Bruno_JExpBot2016 | petab | 7 | 18 | 7 | 1 | 26 |
| Liu_IFACPapersOnLine2025 | petab | 7 | 8 | 7 | 1 | 25 |
| Rahman_MBS2016 | petab | 7 | 19 | 9 | 1 | 45 |
| Boehm_JProteomeRes2014 | petab | 8 | 9 | 6 | 1 | 28 |
| Elowitz_Nature2000 | petab | 8 | 19 | 18 | 1 | 59 |
| HIRES | classic | 8 | 2 | 2 | 1 | 200 |
| Okuonghae_ChaosSolitonsFractals2020 | petab | 8 | 17 | 14 | 1 | 46 |
| Weber_BMC2015 | petab | 8 | 34 | 26 | 1 | 33 |
| Brannmark_JBC2010 | petab | 9 | 19 | 14 | 1 | 32 |
| Fujita_SciSignal2010 | petab | 9 | 20 | 16 | 1 | 27 |
| Oliveira_NatCommun2021 | petab | 10 | 24 | 10 | 1 | 60 |
| Schwen_PONE2014 | petab | 11 | 15 | 13 | 1 | 32 |
| Raia_CancerResearch2011 | petab | 14 | 21 | 18 | 1 | 26 |
| Zheng_PNAS2012 | petab | 15 | 47 | 32 | 1 | 27 |
| Blasi_CellSystems2016 | petab | 16 | 10 | 8 | 1 | 25 |
| Pollution | classic | 20 | 25 | 25 | 1 | 200 |
| Raimundez_PCB2020 | petab | 22 | 79 | 32 | 1 | 28 |
| Bachmann_MSB2011 | petab | 25 | 39 | 27 | 1 | 29 |
| Isensee_JCB2018 | petab | 25 | 59 | 32 | 1 | 27 |
| Lucarelli_CellSystems2018 | petab | 33 | 107 | 32 | 1 | 30 |
| Laske_PLOSComputBiol2019 | petab | 34 | 69 | 6 | 1 | 33 |
| Alkan_SciSignal2018 | petab | 36 | 53 | 32 | 1 | 28 |
| Brusselator1D_N24 | classic | 48 | 3 | 3 | 1 | 100 |
| FitzHughNagumo_N24 | classic | 48 | 5 | 5 | 1 | 100 |
| Giordano_Nature2020 | petab | 51 | 59 | 32 | 1 | 46 |
| SalazarCavazos_MBoC2020 | petab | 75 | 27 | 6 | 1 | 27 |
| Lang_PLOSComputBiol2024 | petab | 124 | 218 | 164 | 1 | 600 |
| Brusselator1D_N64 | classic | 128 | 3 | 3 | 1 | 100 |
| FitzHughNagumo_N64 | classic | 128 | 5 | 5 | 1 | 100 |
| Chen_MSB2009 | petab | 504 | 189 | 152 | 1 | 32 |

## Skipped

_none_

## Figures

| file | shows |
|---|---|
| `01`/`02-work-precision` | achieved error against cost, one panel per problem; down-and-left is better |
| `03-speedup` | per-problem ratio against CVODE, bars growing from parity |
| `04-scaling` | cost against number of states, log-log |
| `05-sens-overhead` | gradient cost in units of plain solves; gray line is the finite-difference cost |
| `06-summary` | one geometric-mean number per mode |
| `07-sens2-cost` | Hessian cost against M (cppDE only) |
| `08-sparse-gain` | dense/sparse ratio per model and backend, bars growing from parity |
| `09-sparse-crossover` | the same ratios against system size |

---

Raw numbers are in `results.csv`: one row per problem / condition /
solver / mode / tolerance.
