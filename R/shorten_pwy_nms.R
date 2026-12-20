#' Shorten pathway names for axis labels
#'
#' Shorten pathway names for axis labels, replacing underscores with spaces and keeping the labels distinct.
#'
#' @param nms Character vector of full pathway names, which should be unique.
#' @param size Maximum number of characters to keep. The suffix that distinguishes labels is in addition to this.
#' @return Character vector of labels whose names are \code{nms}. If labels match, then all but the first get a suffix, such as "(2)".

shorten_pwy_nms <- function(nms, size=100){
  labs <- gsub("_", " ", substr(nms, 1, size))
  ind <- stats::ave(seq_along(labs), labs, FUN=seq_along)
  labs <- ifelse(ind > 1, paste0(labs, " (", ind, ")"), labs)
  # in case a suffixed label matches another pathway's name
  stats::setNames(make.unique(labs, sep=" "), nm=nms)
}
