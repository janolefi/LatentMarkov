# Case studies for "[How to build your latent Markov model - the role of time and space](https://journals.sagepub.com/doi/abs/10.1177/1471082X251355681)"

This repository contains R code for the case studies presented in the paper "[How to build your latent Markov model - the role of time and space](https://journals.sagepub.com/doi/abs/10.1177/1471082X251355681)". The paper provides a unified view on hidden Markov models (HMMs), state-space models (SSMs) and Markov modulated (marked) Poisson processes (MM(M)PPs), discussing model choices regarding the operationalization of time and the state space. The code provided here illustrates the concepts discussed in the paper by fitting the models to example real data.

There are two versions of each case study:

* `updated`: **We recommend starting here.** The case studies written with the current interface of the R package [`LaMa`](https://janolefi.github.io/LaMa/) (version 3.1.0 or later). Each file is self-contained and shows the whole workflow, from the likelihood function to model fitting with automatic differentiation and several starting values, state decoding and model checking.
* `paper`: The original code of the paper. All likelihood functions are in [`likelihood_functions.R`](https://github.com/janolefi/LatentMarkov/blob/main/paper/likelihood_functions.R), both in base R and using `LaMa`. This code was written for older versions of `LaMa` and does not fully run with the current one.

| Case study | Updated | Paper |
|---|---|---|
| Discrete-time HMMs: movement track of an elephant from Etosha National Park | [`HMM.R`](https://github.com/janolefi/LatentMarkov/blob/main/updated/HMM.R) | [`HMM_Application.R`](https://github.com/janolefi/LatentMarkov/blob/main/paper/HMM_Application.R) |
| Continuous-time HMMs: forced expiratory volumes (FEV) measured for lung transplant recipients | [`CTHMM.R`](https://github.com/janolefi/LatentMarkov/blob/main/updated/CTHMM.R) | [`CTHMM_Application.R`](https://github.com/janolefi/LatentMarkov/blob/main/paper/CTHMM_Application.R) |
| SSMs: stochastic volatility model for daily Bitcoin returns | [`SSM.R`](https://github.com/janolefi/LatentMarkov/blob/main/updated/SSM.R) | [`SSM_Application.R`](https://github.com/janolefi/LatentMarkov/blob/main/paper/SSM_Application.R) |
| Continuous-time SSMs: seven-metre throws in handball, to find evidence for a hot hand effect | [`ctSSM.R`](https://github.com/janolefi/LatentMarkov/blob/main/updated/ctSSM.R) | [`ctSSM_Application.R`](https://github.com/janolefi/LatentMarkov/blob/main/paper/ctSSM_Application.R) |
| MMPPs: surfacing times of minke whales | [`MMPP.R`](https://github.com/janolefi/LatentMarkov/blob/main/updated/MMPP.R) | [`MMMPP_Application.R`](https://github.com/janolefi/LatentMarkov/blob/main/paper/MMMPP_Application.R) |

All files need to be run from the top-level folder, e.g. by opening `LatentMarkov.Rproj` in RStudio. The data are either downloaded automatically or included in the folder `data`. The figures presented in the paper are in the folder `figs`, those of the updated case studies in `updated/figs`.

When using `LaMa`, please cite the package as follows:

Fischer Jan-Ole (2026). LaMa: Fast Numerical Maximum Likelihood Estimation for Latent Markov Models. R package version 3.1.0 <https://CRAN.R-project.org/package=LaMa>.

Or in R type `citation(package = "LaMa")`.
