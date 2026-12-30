# This case study illustrates SSMs by fitting a stochastic volatility model
# to daily Bitcoin returns.

# Loading packages --------------------------------------------------------

# install.packages("fHMM")
library(fHMM) # makes downloading financial data really easy
# install.packages("LaMa")
library(LaMa) # also loads RTMB for automatic differentiation


# Downloading data --------------------------------------------------------

data = download_data("BTC-USD", to = "2024-05-31")
data$Date = as.Date(data$Date)
data$return = c(NA, diff(log(data$Close)))
range(data$Date)


# Some EDA ----------------------------------------------------------------

plot(data$Date, data$Close, type = "l", bty = "n", xlab = "date", ylab = "close")
plot(data$Date, data$return, type = "l", bty = "n", xlab = "date", ylab = "returns")

hist(data$return, xlim = c(-0.1, 0.1), prob = TRUE, border = "white",
     breaks = 100, main = "Histogram of returns", xlab = "returns")
# heavier tails than a normal distribution -> stochastic volatility


# Negative log-likelihood function ----------------------------------------

# The log-volatility is an AR(1) process, i.e. the state space is continuous.
# To integrate over it, we divide the essential range of the state process into many
# small intervals. This gives an HMM with a large number of states.

bm = 3.5 # range of the state process: -bm to bm
m = 100  # number of intervals
b = seq(-bm, bm, length = m + 1)   # interval boundaries
h = b[2] - b[1]                    # interval width
bstar = (b[-1] + b[-(m + 1)]) / 2  # interval midpoints

nll = function(par) {
  getAll(par, dat)
  # state process: AR(1) process with stationary initial distribution
  phi = plogis(logit_phi); REPORT(phi)
  sigma = exp(log_sigma); REPORT(sigma)
  Gamma = sapply(bstar, dnorm, mean = phi * bstar, sd = sigma) * h
  delta = dnorm(bstar, 0, sigma / sqrt(1 - phi^2)) * h
  # state-dependent process: normal distribution, standard deviation depends on the state
  beta = exp(log_beta); REPORT(beta)
  REPORT(mu)
  allprobs = statedens(y, dnorm, mu, beta * exp(bstar / 2))
  # forward algorithm
  -forward(delta, Gamma, allprobs)
}


# Model fitting -----------------------------------------------------------

# With a large and dense transition matrix, each matrix product should be a single
# operation for the automatic differentiation. This saves a lot of memory.
TapeConfig(matmul = "atomic")

dat = list(y = data$return)

# initial parameters
par = list(
  logit_phi = qlogis(0.9),
  log_sigma = log(0.65),
  log_beta = log(0.02),
  mu = 0.001
)

obj = MakeADFun(nll, par, silent = TRUE)

# Several starts to avoid local optima. The mean return mu is close to zero and
# not on the log scale, so it needs much smaller perturbations.
# Each fit takes a while, so we stop once the best optimum was found 3 times.
opt = multistart(obj,
                 sd = list(logit_phi = 0.5, log_sigma = 0.5, log_beta = 0.5, mu = 0.001),
                 stop = "hits", hits = 3, seed = 123)
opt$runs

mod = lama(obj)
summary(mod)


# Results -----------------------------------------------------------------

# standard errors from the Hessian, computed by finite differences of the gradient:
# with many states, this needs much less memory than an exact Hessian, e.g. in confint(mod)
# (small steps, as mu and its standard error are very small)
H = optimHess(opt$par, obj$fn, obj$gr,
             control = list(ndeps = rep(1e-4, 4)))
se = sqrt(diag(solve(H)))
ci = cbind(lower = opt$par - 1.96 * se, upper = opt$par + 1.96 * se)

# estimates and 95% confidence intervals on the natural scale
round(c(mod$phi, plogis(ci["logit_phi", ])), 3)
round(c(mod$sigma, exp(ci["log_sigma", ])), 3)
round(c(mod$beta, exp(ci["log_beta", ])), 3)
round(c(mod$mu, ci["mu", ]), 4) # expected return slightly positive

# is the range of the state process large enough?
qnorm(0.025, 0, mod$sigma / sqrt(1 - mod$phi^2)) # 0.025 quantile of stationary distribution

# model check: pseudo-residuals
plot(mod)


# State decoding ----------------------------------------------------------

# Each row of the local state probabilities is the distribution of the log-volatility
# at one day, given all returns. We use its mean and the central 68% (one standard deviation).
probs = stateprobs(mod)
g_mean = as.vector(probs %*% bstar)
cdf = t(apply(probs, 1, cumsum))
g_lower = bstar[max.col(cdf >= pnorm(-1), "first")]
g_upper = bstar[max.col(cdf >= pnorm(1), "first")]

# transforming to the volatility: state-dependent standard deviation of the returns
volatility = function(g) mod$beta * exp(g / 2)


# Figure as shown in the paper --------------------------------------------

color = LaMaColors(1)

pdf("./updated/figs/ssm_decoded.pdf", width = 6.5, height = 5)
par(mfrow = c(1, 1), mar = c(4.5, 4, 2, 4) + 0.1)

ind = (nrow(data) - 1000):nrow(data) # last 1000 days
date = data$Date[ind]
plot(date, data$return[ind], type = "l", bty = "n", yaxt = "n",
     ylim = c(-0.4, 0.2), xlab = "Date", ylab = "")

# the volatility is drawn below the returns, with its own axis on the right
polygon(c(date, rev(date)), 2 * volatility(c(g_lower[ind], rev(g_upper[ind]))) - 0.4,
        col = adjustcolor(color, 0.5), border = NA)
lines(date, 2 * volatility(g_mean[ind]) - 0.4, col = color)

axis(2, at = seq(-0.2, 0.2, by = 0.1))
axis(4, at = seq(-0.4, -0.1, by = 0.1), labels = seq(0, 0.15, by = 0.05))
mtext("Return", side = 2, line = 3, at = 0)
mtext("Volatility", side = 4, line = 3, at = -0.3)
dev.off()


# Calculating VaR for model validation ------------------------------------

# We fit the model to the data before 2021 and use it to forecast each day since then.
train = data$Date < "2021-01-01"

dat = list(y = data$return[train])
par = mod$par           # starting at the estimates from all data
rm(obj, mod); gc()      # with many states, RTMB objects take a lot of memory
obj_train = MakeADFun(nll, par, silent = TRUE)
opt_train = multistart(obj_train,
                       sd = list(logit_phi = 0.5, log_sigma = 0.5, log_beta = 0.5, mu = 0.001),
                       stop = "hits", hits = 3, seed = 123)
mod_train = lama(obj_train)
summary(mod_train)

# the model with these estimates (no fitting) for all data
dat = list(y = data$return)
mod_all = lama(MakeADFun(nll, mod_train$par, silent = TRUE))

# state distribution of each day given only the returns of the previous days
forecast = stateprobs(mod_all, forecast = TRUE)

# probability of a return at most as large as the one observed, under the forecast distribution
cdf_states = sapply(bstar, function(g) {
  pnorm(data$return, mod_all$mu, mod_all$beta * exp(g / 2))
})
p = rowSums(forecast * cdf_states)

# The return is below the 1% value at risk if this probability is below 0.01.
# This should happen on about 1% of the days.
round(mean(p[!train] < 0.01), 4)
