#' Add shapes if there are more groups than default shapes
#'
#' \pkg{ggplot2} has six default shapes, and does not draw points of other groups.
#'
#' @param ggp A ggplot object.
#' @param dat Data frame being plotted.
#' @param shape Column name of \code{dat} mapped to shape, or \code{NULL}.
#' @return A ggplot object.

add_shapes <- function(ggp, dat, shape=NULL){
  if (is.null(shape) || !(shape %in% colnames(dat)) || is.numeric(dat[[shape]])) return(ggp)
  n.shp <- length(unique(stats::na.omit(dat[[shape]])))
  # first six are the defaults
  shps <- c(16, 17, 15, 3, 7, 8, 0:2, 4:6, 9:14, 18, 21:25)
  if (n.shp <= 6) return(ggp)
  if (n.shp > length(shps)) warning("More groups than shapes, so some groups share a shape.", call. = FALSE)
  ggp + ggplot2::scale_shape_manual(values = rep_len(shps, n.shp))
}
