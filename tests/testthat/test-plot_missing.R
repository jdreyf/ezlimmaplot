set.seed(1)
mu0 <- stats::rnorm(60, mean=8)
miss <- t(sapply(mu0, \(u) ifelse(stats::runif(20) < stats::pnorm(2 - 0.35*u), NA, stats::rnorm(20, mean=u, sd=0.2))))
miss <- miss[rowMeans(is.na(miss)) < 1, ]

test_that("p-value accounts for number of samples", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  # independent of plot_missing's proportions & weights: model counts
  mu <- rowMeans(miss, na.rm=TRUE)
  for (link in c("logit", "probit")){
    fm <- stats::glm(cbind(rowSums(is.na(miss)), rowSums(!is.na(miss))) ~ mu, family=stats::binomial(link=link))
    pv <- summary(fm)$coefficients["mu", "Pr(>|z|)"]
    expect_silent(ggp <- plot_missing(miss, link=link, family="binomial"))
    expect_equal(ggp$labels$title, paste("Abundance-dependent missingness p =", signif(pv, 3)))
    # curve is from the link that was fit
    ld <- ggplot2::layer_data(ggp, 2)
    inv <- list(logit=stats::plogis, probit=stats::pnorm)[[link]]
    expect_equal(ld$y, unname(inv(stats::coef(fm)[1] + stats::coef(fm)[2]*ld$x)), tolerance=1e-6)
  }
})

test_that("quasibinomial is the default & allows for overdispersion", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  mu <- rowMeans(miss, na.rm=TRUE)
  n.miss <- rowSums(is.na(miss))
  n <- ncol(miss)
  for (link in c("logit", "probit")){
    fm <- stats::glm(cbind(n.miss, n - n.miss) ~ mu, family=stats::binomial(link=link))
    # deviance dispersion, at least 1, & t-test by hand
    disp <- max(1, sum(stats::residuals(fm, type="deviance")^2)/fm$df.residual)
    tt <- stats::coef(summary(fm))["mu", "z value"]/sqrt(disp)
    pv <- 2*stats::pt(-abs(tt), df=fm$df.residual)
    ggp <- plot_missing(miss, link=link)
    expect_equal(ggp$labels$title, paste("Abundance-dependent missingness p =", signif(pv, 3)))
    expect_equal(ggp$labels$subtitle, paste("quasibinomial", link, "fit in red"))
    # same fitted curve as binomial
    expect_equal(ggplot2::layer_data(ggp, 2)$y, ggplot2::layer_data(plot_missing(miss, link=link, family="binomial"), 2)$y)
  }
  expect_error(plot_missing(miss, family="poisson"))
})

test_that("quasibinomial dispersion is from deviance & at least 1", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  ttl <- function(fm, disp) paste("Abundance-dependent missingness p =",
                                  signif(2*stats::pt(-abs(stats::coef(summary(fm))[2, "z value"]/sqrt(disp)), df=fm$df.residual), 3))
  bfit <- function(m){
    mu <- rowMeans(m, na.rm=TRUE)
    k <- rowSums(is.na(m))
    stats::glm(cbind(k, ncol(m) - k) ~ mu, family=stats::binomial)
  }
  set.seed(2)
  mu0 <- stats::rnorm(80, mean=8)
  # overdispersed: missingness probability varies between analytes beyond what abundance explains
  pr <- stats::pnorm(2 - 0.3*mu0 + stats::rnorm(80, sd=0.8))
  od <- t(sapply(seq_along(mu0), \(i) ifelse(stats::runif(20) < pr[i], NA, stats::rnorm(20, mean=mu0[i], sd=0.2))))
  od <- od[rowMeans(is.na(od)) < 1 & rowMeans(is.na(od)) > 0, ]
  fm <- bfit(od)
  disp <- stats::deviance(fm)/fm$df.residual
  expect_gt(disp, 1.5)
  expect_equal(plot_missing(od)$labels$title, ttl(fm, disp))

  # a missing value in an analyte with a fitted proportion near 0: Pearson dispersion blows up, deviance does not
  out <- rbind(od, c(NA, rep(60, ncol(od) - 1)))
  fm2 <- bfit(out)
  dev2 <- stats::deviance(fm2)/fm2$df.residual
  expect_gt(sum(stats::residuals(fm2, type="pearson")^2)/fm2$df.residual, 10*dev2)
  expect_equal(plot_missing(out)$labels$title, ttl(fm2, max(1, dev2)))

  # underdispersed: missingness is nearly all-or-none by abundance, so dispersion is set to 1
  ud <- matrix(stats::rnorm(40*10, mean=rep(1:40, 10)), nrow=40)
  ud[1:12, 1:9] <- NA
  ud[13:15, 1:5] <- NA
  fm3 <- bfit(ud)
  expect_lt(stats::deviance(fm3)/fm3$df.residual, 1)
  expect_equal(plot_missing(ud)$labels$title, ttl(fm3, 1))
})
