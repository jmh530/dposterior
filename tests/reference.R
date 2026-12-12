library(posterior)
stopifnot(packageVersion("posterior") == "1.5.0")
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
