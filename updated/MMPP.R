# This case study illustrates MMPPs by analysing the surfacing times of minke whales.

# Loading packages --------------------------------------------------------

# install.packages("LaMa")
library(LaMa) # also loads RTMB for automatic differentiation


# Loading the minke whale data --------------------------------------------

surftimes = readRDS("./data/minkewhales.rds") # surfacing times of 4 whales in seconds


# Some EDA ----------------------------------------------------------------

pdf("./updated/figs/mmpp_divetimes.pdf", width = 7, height = 4)
par(mfrow = c(4, 1), mar = c(4.1, 2, 0, 2) + 0.1)
for (i in 1:4) {
  plot(surftimes[[i]], rep(1, length(surftimes[[i]])), ylim = c(0, 1.5), type = "h",
       yaxt = "n", xaxt = "n", xlab = "Dive time in seconds", ylab = "",
       bty = "n", xlim = c(0, 3500), col = "darkblue", lwd = 1)
  axis(1, at = seq(0, 3500, 500))
}
dev.off()


# Negative log-likelihood function ----------------------------------------

# In an MMPP, the surfacing times themselves are the observations: the whale surfaces
# at a rate lambda that depends on the current state of a continuous-time Markov chain.

nll = function(par) {
  getAll(par, dat)
  # state-dependent surfacing rates
  lambda = cumsum(exp(log_lambda)); REPORT(lambda) # increasing, so the states keep their order
  # state process
  Q = generator(log_q); REPORT(Q)
  delta = stationary_ct(Q)
  Gamma = tpm_ct(Q, timediff, rates = lambda) # exp((Q - Lambda) * dt)
  # each surfacing contributes the rate of the current state, except for the first one
  n = length(timediff) + 1
  allprobs = matrix(1, n, 2)
  allprobs[-1, ] = rep(lambda, each = n - 1)
  # forward algorithm
  -forward(delta, Gamma, allprobs)
}


# Model fitting -----------------------------------------------------------

# initial parameters
rates = 1 / quantile(unlist(surftimes), c(0.8, 0.2)) # slow and fast surfacing
par = list(
  log_lambda = log(c(rates[1], rates[2] - rates[1])), # first rate and increment
  log_q = log(rep(1 / 90, 2))
)

# separate models for all animals
nWhales = length(surftimes)
Lambdas = matrix(NA, nWhales, 2) # surfacing rates
Dwell = matrix(NA, nWhales, 2)   # mean dwell times
states = list()                  # decoded states

for (i in 1:nWhales) {
  dat = list(timediff = diff(surftimes[[i]]))
  obj = MakeADFun(nll, par, silent = TRUE)
  # several starts to avoid local optima
  opt = multistart(obj, seed = 123)
  mod = lama(obj)
  print(summary(mod))

  Lambdas[i, ] = mod$lambda
  Dwell[i, ] = -1 / diag(mod$Q)
  states[[i]] = viterbi(mod)

  rm(obj, opt, mod); gc() # RTMB objects can take a lot of memory
}


# Results -----------------------------------------------------------------

# average waiting time between two surfacings in each state (in seconds)
round(1 / Lambdas, 2)
# average dwell time in each state (in seconds)
round(Dwell, 2)

# decoded states
color = LaMaColors(2)
par(mfrow = c(4, 1), mar = c(4.1, 2, 0, 2) + 0.1)
for (i in 1:nWhales) {
  plot(surftimes[[i]], rep(1, length(surftimes[[i]])), ylim = c(0, 1.5), type = "h",
       yaxt = "n", xlab = "Dive time in seconds", ylab = "",
       bty = "n", xlim = c(0, 3500), col = color[states[[i]]], lwd = 1)
}
