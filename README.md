# Physics-informed inverse problems with unknown noise: MATLAB code and data

MATLAB code for the manuscript "Physics-informed inverse problems with unknown noise: degeneracy, an evidence-based remedy, and application to dengue under reactive control".

Authors: Adamu Yusha'u, Usa Wannasingha Humphries, Angkool Wangwongchai (King Mongkut's University of Technology Thonburi).

TODO before publishing: check that the TRENDS licence allows redistribution of the case series; add the archive DOI.

No toolboxes are needed. The programs were tested with GNU Octave 8.4; `run_thailand` to `run_variants`, `run_sirs`, `run_posterior`, `run_forecast` and `run_bayes_factor` were also run in MATLAB.

## Start here (one to three minutes)
    cd matlab
    run_thailand
Expected: loss about 2284.5, recovery time 42 days, noise 0.21, eta 0.38, control memory 437 days.

## Programs
| Result in the paper | Program | Approximate time |
|---|---|---|
| Fit to Thailand | `run_thailand` | 1 to 3 minutes |
| Hopf curves (Figure 1) | `hopf_bifurcation_dengue` | minutes |
| Stochastic threshold (Figure 2) | `stochastic_threshold_dengue` | minutes |
| Theorem 8 | `run_theorem8` | seconds |
| Attainable precision (Table 5) | `run_precision` | minutes |
| Recovery of parameters (Table 6, Figure 3) | `run_recovery` | 1 to 3 hours |
| the same with the numerical solver | `run_recovery(1:24,true)` | many hours |
| Conventional PINNs (Table 7) | `run_conventional` | several hours |
| SIRS model (Table 8) | `run_sirs` | hours; `run_sirs(1:24,0)` without sampling is faster |
| Coverage of credible intervals | `run_coverage` | many hours |
| Posterior for Thailand (Table 9, Figure 4) | `run_posterior`, then `fig_thailand` | hours |
| Model variants (Table 10) | `run_variants` | about 1 hour |
| Posterior of a variant | `run_posterior('no_control')`, also `'constant_traits'`, `'reporting03'`, `'infectious9'` | hours |
| Bayes factor | `run_bayes_factor` after `run_posterior` | many hours |
| Dynamical regime | `run_regime` | seconds |
| Forecasts (Table 11, Figure 5) | `run_forecast` after the three posteriors, then `fig_forecast` | about 5 hours; `run_forecast({'arima','season','walk','lstm'})` takes minutes |
| Explicit mosquito recruitment | `run_recruitment` | hours |

`run_rest` runs the remaining long programs one after another once `run_posterior` is finished; `run_rest('C')` runs the long checks.

Long programs can be shortened, for example `run_posterior('main',1:2,500,1500)` or `run_recovery([1 13])`. `help run_posterior` shows the options. Results are written to `matlab/results/`. `fig_thailand` and `fig_forecast` use these results if they exist and otherwise the stored results of the paper (`fig_*_data.mat`).

## The method in the code (`matlab/core`)
| Step | Function |
|---|---|
| Data, climate, priors | `setup_dengue`, `model_variant` |
| Flux to states and noise | `dengue_states` |
| Joint loss and its gradient (adjoint method) | `joint_loss` |
| Evidence term | `evidence_term` |
| Training of the network and the parameters | `train_flux` |
| Nonlinear model without network | `simulate_paths`, `laplace_solver`, `solver_fit` |
| Hamiltonian Monte Carlo | `hmc_sample`, `posterior_dengue` |

## Data
| File | Content |
|---|---|
| `data/national_weekly.csv` | Weekly dengue cases (DF, DHF, DSS, total), population and stringency index, Thailand |
| `data/climate_2015_2025.csv` | Weekly national climate |
| `data/simulated_dengue.mat`, `data/simulated_sirs.mat` | The simulated series of Tables 6 to 8 with their true parameters and noise |

Sources: cases and populations are from the TRENDS dataset (https://doi.org/10.5281/zenodo.20269896); populations are civil-registration figures of the Department of Provincial Administration, Thailand; climate is from NASA POWER (https://power.larc.nasa.gov); the stringency index is from the Oxford COVID-19 Government Response Tracker. The variant without Mae Hong Son needs provincial data, which are not included.

## Licence
The code is available under the MIT licence (file `LICENSE`). This licence does not cover the data from other sources: the TRENDS case and population data, the NASA POWER climate data and the stringency index keep the terms of their providers.

## Figures of the paper
| Figure | Drawn in | In this repository |
|---|---|---|
| 1 (Hopf curves) | Python | `hopf_bifurcation_dengue` computes the same curves |
| 2 (stochastic threshold) | MATLAB | `stochastic_threshold_dengue` |
| 3 (recovery of parameters) | Python | `run_recovery` draws the same figure from a new MATLAB calculation; small differences are possible |
| 4 (Thailand) | MATLAB | `fig_thailand` with the stored results of the paper (`fig_thailand_data.mat`) |
| 5 (forecasts) | MATLAB | `fig_forecast` with the stored results of the paper (`fig_forecast_data.mat`) |

To redraw Figures 4 and 5 exactly as in the paper, run `fig_thailand` and `fig_forecast` before `run_posterior` and `run_forecast`, or without a `results` folder. The simulated series in `data/` were generated by the Python version and are stored, so that both versions use the same data.

## Agreement with the published numbers
The numbers in the paper were computed with a Python version of the same method. The MATLAB code was compared with it (run in GNU Octave 8.4):

| Quantity | Agreement |
|---|---|
| Joint loss, evidence term and gradients, nine model variants | 6 to 8 decimals |
| Nonlinear model and marginal loss | 12 digits, 6 decimals |
| Fit to Thailand | same loss (2284.46) and estimates |
| Table 5 | same up to the random numbers |
| Table 6, six of the 24 series | same estimates to about 1% |
| Table 7 | only two of 48 runs repeated, similar results |
| Table 8, all series, without sampling | same up to the random initial network |
| Table 9 | full run in MATLAB: agrees within the sampling error |
| Bayes factor, 2016-2023 | full run in MATLAB: 8 to 10, Python 12 (paper: about 10) |
| Table 10 | same rows, except small differences without the yearly pattern |
| Table 11, ARIMA, season, random walk | same within 0.01 |
| Table 11, SIR with LSTM | depends on the random initial network (all horizons: 1.16 instead of 1.03) |
| Table 11, this model | same posterior draws: medians within about 2%; full run in MATLAB with new draws: all horizons within 0.03 |

Not run at full length in MATLAB code: `run_bayes_factor('2025-12-31')`, `run_coverage`, `run_recovery` with the solver, `run_recruitment`. Results that use random numbers differ slightly from run to run and between MATLAB and Octave.
