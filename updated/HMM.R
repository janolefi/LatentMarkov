# This case study illustrates discrete-time HMMs by analysing the movement track 
# of an elephant from Etosha National Park.

# Loading packages --------------------------------------------------------

# install.packages("LaMa")
library(LaMa) # also loads RTMB for automatic differentiation
# install.packages("moveHMM")


# Loading the data --------------------------------------------------------

elephant = read.csv("http://www.rolandlangrock.com/elephant_data.csv")

# Originally, 15 elephants from the Etosha National Park were fitted with GPS
# collars to collect hourly movement data (Tsalyuk et al., 2019).
# For simplicity, the raw data have already been preprocessed and we consider
# the track of only one individual.


# Some preprocessing ------------------------------------------------------

elephant$timestamp = as.POSIXct(elephant$timestamp, format = "%Y-%m-%d %H:%M:%S", tz = "GMT")

## calculating step lengths and turning angles
data = moveHMM::prepData(trackData = elephant,
                         coordNames = c("location.long", "location.lat"),
                         type = "LL")

# we only have 2 step lengths that are exactly zero, which does not justify a
# zero-inflated distribution. The gamma distribution has no mass at zero, so we treat
# them as missing (a tiny replacement value would have a large influence on the fit).
sum(data$step == 0, na.rm = TRUE)
data$step[which(data$step == 0)] = NA

## time of day: the hourly positions are all recorded at 0:42, 1:42, ..., 23:42
data$tod = as.numeric(format(data$timestamp, "%H")) + 1 # index 1, ..., 24
hours = 0:23 + 42 / 60 # the actual time belonging to each index


# EDA ---------------------------------------------------------------------

nrow(data)
summary(data$step)
range(data$timestamp)

par(mfrow = c(1, 2))
hist(data$step, breaks = 50, border = "white", main = "", xlab = "Step length (km)")
hist(data$angle, breaks = 20, border = "white", main = "", xlab = "Turning angle (radians)")


# Homogeneous HMM ---------------------------------------------------------

# negative log-likelihood function
nll = function(par) {
  getAll(par, dat) # makes all parameters and data available by name
  # parameters of the state-dependent distributions
  mu = cumsum(exp(log_mu)); REPORT(mu) # increasing means, so the states keep their order
  sigma = exp(log_sigma); REPORT(sigma)
  REPORT(mu_turn)
  kappa = exp(log_kappa); REPORT(kappa)
  # state process
  Gamma = tpm(eta)
  # state-dependent densities: gamma for step length, von Mises for turning angle
  allprobs = statedens(step, dgamma2, mu, sigma) *
    statedens(angle, dvm, mu_turn, kappa)
  # forward algorithm, starting in the stationary distribution
  -forward("stationary", Gamma, allprobs)
}

dat = list(step = data$step, angle = data$angle)

# initial parameters
par = list(
  log_mu = log(c(0.1, 0.3, 0.6)),    # first mean and increments: means 0.1, 0.4, 1
  log_sigma = log(c(0.1, 0.4, 1)),
  mu_turn = rep(0, 3),
  log_kappa = log(c(0.1, 0.9, 2)),
  eta = rep(-2, 6)                   # t.p.m. parameters on the logit scale
)

# automatic differentiation: gives us the gradient of the likelihood
obj = MakeADFun(nll, par, silent = TRUE)

# The likelihood can have several local optima, so we start the optimisation
# from several random perturbations of the initial parameters.
opt = multistart(obj, seed = 123)
opt$runs # all runs: how many reached the best likelihood?

mod1 = lama(obj) # model object built from the best run
summary(mod1) # state process and state-dependent distributions, e.g. also available as mod1$mu

# state-dependent and marginal distributions
plot(mod1, type = "statedens", breaks = 50)

# model check: pseudo-residuals should be standard normal
plot(mod1)

# state decoding
color = LaMaColors(3)
states = viterbi(mod1)

par(mfrow = c(1, 1))
plot(data$x, data$y, type = "l", col = "grey", xlab = "x", ylab = "y")
points(data$x, data$y, pch = 20, col = adjustcolor(color[states], 0.4))

plot(data$timestamp, data$step, col = color[states], bty = "n",
     xlab = "time", ylab = "step length")


# Covariate effect: time of day -------------------------------------------

# We suspect the animal's behaviour varies with the time of day.
# Thus we include the time of day as a covariate in the state process.

# negative log-likelihood function: only the state process changes
nll_tod = function(par) {
  getAll(par, dat)
  # parameters of the state-dependent distributions
  mu = cumsum(exp(log_mu)); REPORT(mu)
  sigma = exp(log_sigma); REPORT(sigma)
  REPORT(mu_turn)
  kappa = exp(log_kappa); REPORT(kappa)
  # state process: one t.p.m. for each time of day
  Gamma = tpm(beta, Z)
  # state-dependent densities
  allprobs = statedens(step, dgamma2, mu, sigma) *
    statedens(angle, dvm, mu_turn, kappa)
  # forward algorithm, starting in the periodically stationary distribution
  -forward("stationary", Gamma, allprobs, tod = tod)
}

dat = list(
  step = data$step,
  angle = data$angle,
  tod = data$tod,
  Z = cosinor(hours, period = 24) # design matrix with sine and cosine of the time of day
)

# initial parameters: the estimates of the homogeneous model and no effect of time of day
par = as.list(mod1$par[c("log_mu", "log_sigma", "mu_turn", "log_kappa")])
par$beta = cbind(mod1$par$eta, 0, 0) # intercept, sine and cosine

obj = MakeADFun(nll_tod, par, silent = TRUE)
opt = multistart(obj, sd = 0.5, seed = 123)
opt$runs

mod2 = lama(obj)
summary(mod2)

# time of day clearly improves the model
AIC(mod1, mod2)
BIC(mod1, mod2)

plot(mod2)


# Periodically stationary distribution ------------------------------------

# state occupancy probabilities over the day for given coefficients.
# Gamma[, , t] is the transition into time t, thus row t of stationary_p() is
# the distribution one hour earlier.
shifts = seq(0, 0.75, by = 0.25) # every 15 minutes for a smooth curve
occupancy = function(beta) {
  Delta = NULL
  for (s in shifts) {
    Gamma = tpm(beta, cosinor(0:23 + s + 1, period = 24))
    Delta = rbind(Delta, stationary_p(Gamma))
  }
  time = rep(0:23, length(shifts)) + rep(shifts, each = 24)
  Delta = Delta[order(time), ]
  rbind(Delta, Delta[1, ]) # 24:00 is the same as 0:00
}
time = seq(0, 24, by = 0.25)
Delta = occupancy(mod2$beta)

# confidence bands via Monte Carlo:
# sampling from the approximate normal distribution of the MLE
set.seed(123)
samples = MCreport(mod2, nSamples = 1000)
Deltas = sapply(samples$beta, occupancy, simplify = "array")
lower = apply(Deltas, 1:2, quantile, probs = 0.025)
upper = apply(Deltas, 1:2, quantile, probs = 0.975)


# Full figure -------------------------------------------------------------
# as shown in the paper

pdf("./updated/figs/hmm_elephant.pdf", width = 8, height = 3)

layout(matrix(c(1, 1, 1, 2, 3, 4), nrow = 2, byrow = TRUE), heights = c(0.15, 1))
par(mar = c(0, 2, 1, 1))
plot.new()
legend("top", col = c(color, "black"), lty = c(1, 1, 1, 2), lwd = 2, horiz = TRUE, bty = "n",
       legend = c("Resting", "Searching & foraging", "Travelling", "Marginal distribution"))

# state-dependent distributions
par(mar = c(5.5, 4, 2, 1))
plot(mod1, type = "statedens", stream = "step", breaks = 50, xlim = c(0, 4), ylim = c(0, 2),
     main = "", xlab = "Step length (km)", legend = FALSE)
plot(mod1, type = "statedens", stream = "angle", breaks = seq(-pi, pi, length = 20),
     main = "", xlab = "Turning angle (radians)", legend = FALSE)

# periodically stationary distribution
plot(NA, xlim = c(0, 24), ylim = c(0, 1), bty = "n", xaxt = "n",
     xlab = "Time of day", ylab = "State occupancy probabilities")
axis(1, at = seq(0, 24, by = 4))
for (j in 1:3) {
  polygon(c(time, rev(time)), c(lower[, j], rev(upper[, j])),
          col = adjustcolor(color[j], 0.2), border = NA)
  lines(time, Delta[, j], lwd = 2, col = color[j])
}

dev.off()
