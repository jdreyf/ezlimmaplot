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
    expect_silent(ggp <- plot_missing(miss, link=link))
    expect_equal(ggp$labels$title, paste("Abundance-dependent missingness p =", signif(pv, 3)))
    # curve is from the link that was fit
    ld <- ggplot2::layer_data(ggp, 2)
    inv <- list(logit=stats::plogis, probit=stats::pnorm)[[link]]
    expect_equal(ld$y, unname(inv(stats::coef(fm)[1] + stats::coef(fm)[2]*ld$x)), tolerance=1e-6)
  }
})
