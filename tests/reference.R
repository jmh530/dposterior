library(posterior)
stopifnot(packageVersion("posterior") == "1.8.1")
stopifnot("mad" %in% default_summary_measures(),
          mad(matrix(c(1, 2, 3, 4, 8, 99), ncol=2)) == 2.9652,
          mad(c(1, 1, 4, 5, 9)) == 4.4478)
check <- function(x) {
  print(c(split=rhat_basic(x), modern=rhat(x), bulk=ess_bulk(x),
          tail=ess_tail(x), mean=ess_mean(x), mcse=mcse_mean(x)), digits=17)
}
fixture <- function(n) outer(0:(n-1), 0:3, function(i,j)
    ((i*i + 17*i + 31*j + i*j) %% 101) - 50)
x <- fixture(101)
check(x)
check(sweep(x, 2, c(0,0,0,80), "+"))
check(sweep(x, 2, c(1,1,1,5), "*"))
check(fixture(100))
check(fixture(7))
check(matrix(rep(1:2, 40), ncol=4))
check(outer(1:100,0:3,"+"))
check(cbind(rep(1,101), x[,2:4]))
check(matrix(rep(1:4, each=20), ncol=4))

# Local ESS from explicit interval indicators, with cutoffs before splitting.
local_ess <- function(z, lower, upper) {
  q <- quantile(z, c(lower, upper), type=7)
  inside <- (lower == 0 | z > q[1]) & z <= q[2]
  ess_mean(1 * inside)
}
stopifnot(abs(local_ess(fixture(100), .25, .5) - 359.64559140578802) < 1e-10,
          abs(local_ess(x, .05, .95) - 266.18712609770802) < 1e-10)

for (z in list(x, fixture(100), outer(1:100,0:3,"+"))) {
  print(c(ess_sd(z), mcse_sd(z), ess_quantile(z, c(.05,.25,.5,.95)),
          mcse_quantile(z, c(.05,.25,.5,.95))), digits=17)
}

# The upper indicator includes all draws tied at the maximum.
binary <- matrix(rep(0:1, 10), ncol=1)
stopifnot(ess_tail(binary) == 10, ess_quantile(binary, .95) == 10,
          mcse_quantile(binary, .95) == 0)

# Odd ramp used in the SD scaling regression. Squared deviations give
# a different ESS from the absolute deviations used by posterior 1.5.0.
ramp <- matrix(0:12, ncol = 1)
stopifnot(abs(ess_sd(ramp) - 7.6326846528084875) < 1e-12,
          abs(mcse_sd(ramp) - 0.60024380579421355) < 1e-12)

# Balanced binary draws have constant squared deviations.
for (n in 3:100) {
  for (v in list(rep(0:1, each=n), rep(0:1, n))) {
    z <- matrix(v, ncol=1)
    y <- (z - mean(z))^2
    stopifnot(all(y == .25), is.na(ess_sd(z)), is.na(mcse_sd(z)))
  }
}

# Boundary for an almost cancelling first pair, used in tests/stress.d
alternating <- matrix(rep(c(0,1), 1000000), ncol=1)
print(ess_bulk(alternating), digits=17)
alternating[2] <- 0
print(ess_bulk(alternating), digits=17)
