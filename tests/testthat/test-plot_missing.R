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
    # independent of glm's quasibinomial: Pearson dispersion & t-test by hand
    disp <- sum(stats::residuals(fm, type="pearson")^2)/fm$df.residual
    tt <- stats::coef(summary(fm))["mu", "z value"]/sqrt(disp)
    pv <- 2*stats::pt(-abs(tt), df=fm$df.residual)
    ggp <- plot_missing(miss, link=link)
    expect_equal(ggp$labels$title, paste("Abundance-dependent missingness p =", signif(pv, 3)))
    expect_equal(ggp$labels$subtitle, paste("quasibinomial", link, "fit in red"))
    # same fitted curve as binomial
    expect_equal(ggplot2::layer_data(ggp, 2)$y, ggplot2::layer_data(plot_missing(miss, link=link, family="binomial"), 2)$y)
  }
  # p-value differs from binomial
  expect_false(identical(ggp$labels$title, plot_missing(miss, link=link, family="binomial")$labels$title))
  expect_error(plot_missing(miss, family="poisson"))
})
