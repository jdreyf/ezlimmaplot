#' Negative log10 of significances for plotting
#'
#' Negative log10 of p-values or FDRs, where zeros are replaced by the smallest positive value so that they can be plotted.
#'
#' @param sig Numeric vector of p-values or FDRs.
#' @return Numeric vector.

neglog10_sig <- function(sig){
  zero <- !is.na(sig) & sig == 0
  if (any(zero)){
    min.pos <- if (any(sig > 0, na.rm=TRUE)) min(sig[sig > 0], na.rm=TRUE) else .Machine$double.xmin
    message(sum(zero), " significance value(s) of 0 plotted at the smallest positive value, ", signif(min.pos, 3), ".")
    sig[zero] <- min.pos
  }
  -log10(sig)
}
