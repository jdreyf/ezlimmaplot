#' Plot missingness probability against average log abundance
#'
#' Plot missingness probability against average log abundance.
#'
#' @param name File name of the plot.
#' @param alpha Transparency of color for data points. The regression line uses half this transparency.
#' @param link Binomial link to use. Possibilities are logit or probit.
#' @param family Either \code{"quasibinomial"}, which allows for overdispersion, i.e. missingness that varies more between
#' analytes than a binomial distribution allows, or \code{"binomial"}. The p-value is from a t-test for quasibinomial and a z-test
#' for binomial.
#' @param family Either \code{"quasibinomial"}, which allows for overdispersion, i.e. missingness that varies more between
#' analytes than a binomial distribution allows, or \code{"binomial"}. The p-value is from a t-test for quasibinomial and a z-test
#' for binomial.
#' @inheritParams ezheat
#' @return Invisibly, a ggplot object.
#' @export

plot_missing <- function(object, name=NA, alpha=0.5, link=c("logit", "probit"), family=c("quasibinomial", "binomial")){
  link <- match.arg(link)
  family <- match.arg(family)
  stopifnot(sum(is.na(object)) > 0, rowMeans(is.na(object)) < 1)

  na.prop <- rowSums(is.na(object))/ncol(object)
  # na.prop <- na.prop[na.prop != 1]
  # na.logit <- log2(na.prop/(1 - na.prop))
  mu <- rowMeans(object, na.rm=TRUE)
  # each proportion is out of ncol(object) samples, so it needs this weight for a valid standard error & p-value
  fm <- stats::glm(na.prop ~ mu, family=switch(family, quasibinomial=stats::quasibinomial(link = link), binomial=stats::binomial(link = link)),
                   weights = rep(ncol(object), length(mu)))
  # 4th column is Pr(>|t|) for quasibinomial & Pr(>|z|) for binomial
  pv.mu <- summary(fm)$coefficients["mu", 4]
  pv.ttle <- ifelse(pv.mu < 10**-15, "p < 10^(-15)", paste("p =", signif(pv.mu, 3)))

  xx <- seq(from=min(mu), to=max(mu), length.out=10**3)
  # predict applies the inverse of the link that was fit
  y.exp <- stats::predict(fm, newdata=data.frame(mu=xx), type="response")

  gg.df1 <- data.frame(mu, na.prop)
  gg.df2 <- data.frame(xx, y.exp)

  ggp <- ggplot2::ggplot() + ggplot2::geom_point(mapping = ggplot2::aes(mu, na.prop), data = gg.df1, alpha=alpha)+
    ggplot2::geom_point(mapping = ggplot2::aes(xx, y.exp), data=gg.df2, color="red", alpha=alpha/5)+
    ggplot2::labs(x="Average abundance of observed analyte values", y="Proportion of samples analyte is missing",
         title = paste("Abundance-dependent missingness", pv.ttle),
         subtitle = paste(family, link, "fit in red"))

  if (!is.na(name)){
    grDevices::pdf(paste0(name, ".pdf"))
    on.exit(grDevices::dev.off())
  }
  base::plot(ggp)
  return(invisible(ggp))
}
