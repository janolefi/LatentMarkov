# This case study illustrates continuous-time HMMs by analysing data collected
# on forced expiratory volumes (FEV) measured for lung transplant recipients.

# Loading packages --------------------------------------------------------

# install.packages("msm")
library(msm) # contains the data
# install.packages("LaMa")
library(LaMa) # also loads RTMB for automatic differentiation


# Data --------------------------------------------------------------------

data = fev # data from the msm package

## little EDA
nrow(data) # 5896 observations
length(unique(data$ptnum)) # 203 patients
sum(data$fev == 999) # 999 codes death: 96 patients died

# we store death in its own variable
data$dead = as.numeric(data$fev == 999)
data$fev[data$dead == 1] = NA

plot(data$days, data$fev, xlab = "days since transplant", ylab = "FEV", bty = "n", pch = 20)
hist(data$fev, prob = TRUE, border = "white", main = "Histogram of FEV",
     xlab = "FEV", breaks = 100)

# time since the previous observation of the same patient
# (the first value of each patient is not used by the forward algorithm)
data$timediff = c(0, diff(data$days))
data$timediff[!duplicated(data$ptnum)] = 0


# Negative log-likelihood function ----------------------------------------

# Three states: healthy, sick and dead. Patients can only move in this direction
# and death is absorbing. The mean FEV in the healthy and sick state depends on
# whether the patient had an acute infection in the last 14 days.

nll = function(par) {
  getAll(par, dat)
  # state process: generator matrix with structural zeros, filled by row
  #               1->2       1->3       2->1  2->3       3->1  3->2
  Q = generator(c(log_q[1], log_q[2], -Inf, log_q[3], -Inf, -Inf), byrow = TRUE)
  REPORT(Q)
  Gamma = tpm_ct(Q, timediff) # exp(Q * dt) for each time difference
  # initial distribution: nobody is dead at the first observation
  p_sick = plogis(logit_p_sick)
  delta = c(1 - p_sick, p_sick, 0)
  # state-dependent means: one row per observation, one column per state
  REPORT(beta)
  Mu = cbind(1, acute) %*% t(beta)
  sigma = exp(log_sigma); REPORT(sigma)
  # state-dependent densities: death is observed in state 3 and only there.
  # The density of FEV in state 3 is arbitrary, as it is always multiplied by zero.
  allprobs = statedens(fev, dnorm, cbind(Mu, 0), c(sigma, 1)) *
    statedens(dead, dbinom, size = 1, prob = c(0, 0, 1))
  # forward algorithm, summing over all patients
  -forward(delta, Gamma, allprobs, trackID = ptnum)
}


# Model fitting -----------------------------------------------------------

dat = list(
  fev = data$fev,
  dead = data$dead,
  acute = data$acute,
  timediff = data$timediff,
  ptnum = data$ptnum
)

# initial parameters
par = list(
  beta = cbind(intercept = c(100, 50), acute = c(0, 0)), # one row per state
  log_sigma = log(c(15, 15)),
  log_q = log(rep(1 / 100, 3)),
  logit_p_sick = 0
)

obj = MakeADFun(nll, par, silent = TRUE)

# Several starts to avoid local optima. The coefficients in beta are not on the
# log scale, so they need larger perturbations than the other parameters.
opt = multistart(obj, 
                 sd = list(beta = 10, log_sigma = 0.5, log_q = 1, logit_p_sick = 1),
                 seed = 123)
opt$runs

mod = lama(obj)
summary(mod)


# Results -----------------------------------------------------------------

# 95% confidence intervals, beta.3 and beta.4 are the effects of an acute infection
# in the healthy and in the sick state
round(confint(mod), 3)

# generator matrix
Q = mod$Q
rownames(Q) = colnames(Q) = c("healthy", "sick", "dead")
# average number of years it takes to get to next disease stage/ death:
round((1 / Q) / 365, 2)

# decoding states using Viterbi
states = viterbi(mod)

# state frequencies of the living patients without and with acute infection
alive = data$dead == 0
(freq = prop.table(table(acute = data$acute[alive], state = states[alive]), margin = 1))
# probability of being in the diseased state is much higher after infection

# state-dependent distributions and pseudo-residuals of FEV
plot(mod, type = "statedens", stream = "fev", breaks = 100)
plot(mod, stream = "fev")


# Figure as shown in the paper --------------------------------------------

color = LaMaColors(2)
beta = mod$beta

pdf("./updated/figs/cthmm_marginal.pdf", width = 8, height = 4)

# marginal distribution without and with acute infection in the last 14 days
par(mfrow = c(1, 2))
x = seq(0, 150, length = 300)
for (a in 0:1) {
  hist(data$fev[data$acute == a], prob = TRUE, border = "white", ylab = "Density",
       main = paste("acute =", a), xlab = "FEV", breaks = 50, ylim = c(0, 0.02), xlim = c(0, 150))
  # densities weighted by the state frequencies
  dens = matrix(NA, length(x), 2)
  for (j in 1:2) {
    dens[, j] = freq[a + 1, j] * dnorm(x, beta[j, 1] + beta[j, 2] * a, mod$sigma[j])
    lines(x, dens[, j], col = color[j], lwd = 2)
  }
  lines(x, rowSums(dens), lwd = 2, lty = 2)
  if (a == 0) {
    legend("topleft", lwd = 2, col = c(color, "black"), lty = c(1, 1, 2),
           legend = c(paste("State", 1:2), "Marginal"), bty = "n")
  }
}

dev.off()
