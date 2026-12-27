## immigration as a random effect of the year: likelihood, forecast draws and parameter index
fns <- new.env()
sys.source(test_path("..", "..", "R", "objectiveFunctions.R"), envir = fns)
for (e in parse(test_path("..", "..", "mpbRedTopSpread.R"), keep.source = FALSE))
  if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]]) %in% c("paramIndex", "kernelParamCount"))
    eval(e, fns)

cells <- function(n, trees, seed, size = 0.3) {
  set.seed(seed)
  local <- rexp(n, 5) * rbinom(n, 1, 0.3)
  share <- exp(-0.02 * runif(n, 0, 50)); share <- share / sum(share)
  list(obs = rnbinom(n, mu = local + trees * share, size = size), local = local, share = share, size = size)
}

test_that("immigrantLogLik is the likelihood integrated over the year's number of immigrants", {
  for (trees in c(0, 20, 3000, 50000)) for (s in c(0.1, 1, 2.5)) {
    d <- cells(2000, trees, seed = 1)
    ll <- function(x) vapply(x, function(z)
      sum(dnbinom(d$obs, mu = d$local + 10^z * d$share, size = d$size, log = TRUE)) + dnorm(z, 2.5, s, log = TRUE),
      numeric(1))
    x <- seq(-20, 12, by = 0.002) # brute force
    v <- ll(x)
    brute <- max(v) + log(sum(exp(v - max(v))) * 0.002)
    expect_equal(fns$immigrantLogLik(d$obs, d$local, d$share, d$size, 2.5, s), brute, tolerance = 0.05 / abs(brute),
                 label = paste("trees", trees, "sd", s))
  }
})

test_that("the median and sd of yearly immigration are recovered from many years", {
  set.seed(2)
  yrs <- lapply(10^rnorm(40, 2.8, 0.9), function(tr) cells(3000, tr, seed = sample(1e6, 1)))
  nll <- function(q) -sum(vapply(yrs, function(d)
    fns$immigrantLogLik(d$obs, d$local, d$share, d$size, q[1], q[2]), numeric(1)))
  est <- optim(c(2, 0.5), nll, method = "L-BFGS-B", lower = c(-1, 0.05), upper = c(6, 3))$par
  expect_equal(est[1], 2.8, tolerance = 0.15)
  expect_equal(est[2], 0.9, tolerance = 0.25)
})

test_that("drawImmigrants: 90% of new years fall inside the 90% range, whatever the number of training years", {
  set.seed(3)
  for (n in c(4, 12)) {
    inside <- replicate(1500, {
      y <- rnorm(n, 2, 0.5)
      sims <- replicate(300, fns$drawImmigrants(1, mean(y), sqrt(mean((y - mean(y))^2)), n))
      new <- rnorm(1, 2, 0.5)
      new > quantile(sims, 0.05) && new < quantile(sims, 0.95)
    })
    expect_equal(mean(inside), 0.9, tolerance = 0.03)
  }
  expect_error(fns$drawImmigrants(1, 2, 1, 1), "one transition")
  expect_true(all(fns$drawImmigrants(100, 5.9, 3, 4) <= 6))
})

test_that("paramIndex adds the sd only with immigrationByYear", {
  pr <- list(immigration = TRUE, fitNBsize = TRUE)
  a <- fns$paramIndex("mixWeibull", pr)
  b <- fns$paramIndex("mixWeibull", c(pr, immigrationByYear = TRUE))
  expect_null(a$immigrantSd)
  expect_equal(b$immigrantSd, b$immigrantDecay + 1L)
  expect_equal(b$nKernelAndExtra, a$nKernelAndExtra + 1L)
})
