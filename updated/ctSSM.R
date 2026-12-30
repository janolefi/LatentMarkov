# This case study illustrates continuous-time SSMs by analysing seven-metre throws
# in handball to find evidence for a hot hand effect.

# Loading packages --------------------------------------------------------

# install.packages("LaMa")
library(LaMa) # also loads RTMB for automatic differentiation


# Loading data ------------------------------------------------------------

data = read.csv("./data/handball_data_7m.csv")
data = data[nrow(data):1, ] # reverse the order of the data

# only consider players with more than 10 throws
nThrows = table(data$player)
data = data[data$player %in% names(nThrows)[nThrows > 10], ]
data = data[order(data$player), ]

# the first two throws by Uwe Gensheimer are in the wrong order
uwe = which(data$player == "Uwe Gensheimer")
data[uwe[1:2], ] = data[uwe[2:1], ]


# Summary statistics ------------------------------------------------------

# one track is a series of throws by one player in one match
data$uID = paste0(data$matchID, "_", data$player)

length(unique(data$matchID)) # number of matches
summary(as.vector(table(data$uID))) # number of throws by one player in one match


# Preparing data for model fitting ----------------------------------------

# time since the previous throw of the same track in minutes
minutes = as.numeric(as.POSIXct(data$time2, tz = "UTC")) / 60
data$timediff = ave(minutes, data$uID, FUN = function(x) c(NA, diff(x)))

# only keep tracks with more than two throws and without missing time differences
# (the time difference of the first throw is always missing)
trackLength = ave(minutes, data$uID, FUN = length)
nMissing = ave(is.na(data$timediff) * 1, data$uID, FUN = sum)
data = data[trackLength > 2 & nMissing <= 1, ]

nrow(data) # 1131 total throws
length(unique(data$player)) # by 46 players
length(unique(data$matchID)) # in 205 matches


# Negative log-likelihood function ----------------------------------------

# The hotness of a player is an Ornstein-Uhlenbeck process, i.e. both time and
# the state space are continuous. As for the SSM, we divide the range of the state
# process into many small intervals, which gives an HMM with a large number of states.

# The range needs to be large enough to cover the stationary distribution of the state
# process. In the paper, we used -3.5 to 3.5, which is too narrow for these data: it cuts
# off the tails, so that sigma and theta are underestimated. Here, we use -10 to 10 and
# compare the results to those with the range of the paper below.
# A larger range also needs more intervals, so that they do not become too wide.

bm = 10 # range of the state process: -bm to bm
m = 100 # number of intervals
b = seq(-bm, bm, length = m + 1)   # interval boundaries
h = b[2] - b[1]                    # interval width
bstar = (b[-1] + b[-(m + 1)]) / 2  # interval midpoints

# transition probability matrix of the OU process for one time difference dt
tpm_OU = function(dt, theta, sigma) {
  mean = exp(-theta * dt) * bstar
  sd = sigma * sqrt((1 - exp(-2 * theta * dt)) / (2 * theta))
  sapply(bstar, dnorm, mean = mean, sd = sd) * h
}

nll = function(par) {
  getAll(par, dat)
  # state process: OU process with stationary initial distribution
  theta = exp(log_theta); REPORT(theta) # strength of mean reversion
  sigma = exp(log_sigma); REPORT(sigma) # variability
  # one t.p.m. for each unique time difference
  Gamma = lapply(deltat, tpm_OU, theta = theta, sigma = sigma)
  Gamma = array(do.call(c, Gamma), dim = c(m, m, length(deltat)))
  delta = dnorm(bstar, 0, sigma / sqrt(2 * theta)) * h
  # state-dependent process: scoring probability depends on the state
  REPORT(beta)
  allprobs = statedens(success, dbinom, size = 1, prob = plogis(beta + bstar))
  # forward algorithm, summing over all tracks
  -forward(delta, Gamma[, , match2deltat], allprobs, trackID = uID)
}


# Fitting the model -------------------------------------------------------

# With large and dense transition matrices, each matrix product should be a single
# operation for the automatic differentiation. This saves a lot of memory.
TapeConfig(matmul = "atomic")

# There are fewer unique time differences than transitions in the data set, so we
# calculate each transition matrix only once and match them to the observations.
deltat = sort(unique(data$timediff))
match2deltat = match(data$timediff, deltat)
match2deltat[is.na(match2deltat)] = 1 # start of a track: not used by forward()

dat = list(
  success = data$seven_meter_success,
  uID = data$uID,
  deltat = deltat,
  match2deltat = match2deltat
)

# initial parameters
par = list(
  log_theta = log(0.05),
  log_sigma = log(0.7),
  beta = qlogis(0.8)
)

obj = MakeADFun(nll, par, silent = TRUE)

# Several starts to avoid local optima. The perturbations should not be too large here:
# the approximation breaks down if the state process barely moves between two throws
# compared to the interval width h.
opt = multistart(obj, sd = 0.5, seed = 123)
opt$runs

mod = lama(obj)
summary(mod)


# Results -----------------------------------------------------------------

# standard errors from the Hessian, computed by finite differences of the gradient:
# with many states, this needs much less memory than an exact Hessian, e.g. in confint(mod)
H = optimHess(opt$par, obj$fn, obj$gr)
se = sqrt(diag(solve(H)))
ci = cbind(lower = opt$par - 1.96 * se, upper = opt$par + 1.96 * se)

# estimates and 95% confidence intervals
round(c(mod$theta, exp(ci["log_theta", ])), 3)
round(c(mod$sigma, exp(ci["log_sigma", ])), 3)
round(c(mod$beta, ci["beta", ]), 3)

# scoring probability when state process in equilibrium
round(plogis(c(mod$beta, ci["beta", ])), 4)

# is the range of the state process large enough?
qnorm(0.001, 0, mod$sigma / sqrt(2 * mod$theta)) # 0.001 quantile of stationary distribution

# autocorrelation of the OU process
exp(-mod$theta * 5)  # after 5 minutes
exp(-mod$theta * 60) # after 60 minutes (entire game)


# Comparison to the range used in the paper -------------------------------

# with many states, RTMB objects take a lot of memory, so we remove the first one
mod$obj = NULL
rm(obj); gc()

# same likelihood function, but with a smaller range of the state process
bm = 3.5
m = 60
b = seq(-bm, bm, length = m + 1)
h = b[2] - b[1]
bstar = (b[-1] + b[-(m + 1)]) / 2

par = list(
  log_theta = log(0.2),
  log_sigma = log(0.25),
  beta = qlogis(0.8)
)
obj_paper = MakeADFun(nll, par, silent = TRUE)
opt_paper = multistart(obj_paper, sd = 0.5, seed = 123)
mod_paper = lama(obj_paper)
summary(mod_paper)

# the range is less than two standard deviations of the stationary distribution
# estimated with the large range
3.5 / (mod$sigma / sqrt(2 * mod$theta))

# With the large range, the model fits better. The hotness varies more between players
# and games, but is also less persistent.
compare = function(mod) {
  c(theta = mod$theta, sigma = mod$sigma, beta = mod$beta,
    stationary_sd = mod$sigma / sqrt(2 * mod$theta),
    acf_5min = exp(-mod$theta * 5), acf_60min = exp(-mod$theta * 60),
    llk = mod$llk)
}
round(rbind(large_range = compare(mod), paper = compare(mod_paper)), 3)


# Sampling from the fitted OU processes -----------------------------------
# figure as shown in the paper, for both ranges

# simulates an OU process at n time points with distance dt
sim_OU = function(n, dt, theta, sigma) {
  x = numeric(n)
  x[1] = rnorm(1, 0, sigma / sqrt(2 * theta)) # stationary distribution
  sd = sigma * sqrt((1 - exp(-2 * theta * dt)) / (2 * theta))
  for (t in 2:n) x[t] = rnorm(1, exp(-theta * dt) * x[t - 1], sd)
  x
}

dt = 1 / 60 # one second intervals
n = 60 / dt # one hour
time = 1:n * dt
color = c("black", LaMaColors(5))

pdf("./updated/figs/simOU_process.pdf", width = 8, height = 4)
par(mfrow = c(1, 2))
mods = list("Range -10 to 10" = mod, "Range -3.5 to 3.5 (paper)" = mod_paper)
for (name in names(mods)) {
  set.seed(13)
  plot(NA, xlim = c(0, 60), ylim = c(-7, 7), xlab = "Time (minutes)",
       ylab = "Hotness", bty = "n", main = name)
  for (i in 1:6) {
    x = sim_OU(n, dt, mods[[name]]$theta, mods[[name]]$sigma)
    lines(time, x, col = color[i])
  }
}
dev.off()
