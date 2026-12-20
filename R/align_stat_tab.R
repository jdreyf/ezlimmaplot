#' Align stat.tab to the columns of object
#'
#' Align columns of \code{stat.tab} to those of \code{object}, so asterisks in a heatmap are drawn on the right samples.
#'
#' @inheritParams ezheat
#' @return \code{stat.tab} with the same columns, in the same order and with the same names, as \code{object}.

align_stat_tab <- function(stat.tab, object){
  obj.nms <- colnames(object)
  stat.nms <- colnames(stat.tab)
  if (!is.null(obj.nms) && !anyDuplicated(obj.nms) && !anyDuplicated(stat.nms) && all(obj.nms %in% stat.nms)){
    return(stat.tab[, obj.nms, drop=FALSE])
  }
  if (ncol(stat.tab) != ncol(object)){
    stop("stat.tab cannot be aligned to object: colnames(object) are not all in colnames(stat.tab), and stat.tab has ", ncol(stat.tab),
         " columns but object has ", ncol(object), ".", call. = FALSE)
  }
  if (!identical(obj.nms, stat.nms)){
    warning("Column names of stat.tab do not match those of object, so assuming their columns are in the same order.", call. = FALSE)
  }
  colnames(stat.tab) <- obj.nms
  stat.tab
}

#' Align stat.tab to rows of object
#'
#' Select the rows of \code{stat.tab} that correspond to the plotted rows of \code{object}.
#'
#' @param rows Integer indices of the rows of \code{object} to plot.
#' @inheritParams ezheat
#' @return \code{stat.tab} with one row per element of \code{rows}.

align_stat_rows <- function(stat.tab, object, rows){
  if (identical(rownames(stat.tab), rownames(object))) return(stat.tab[rows,, drop=FALSE])
  nms <- rownames(object)[rows]
  # match is exact, whereas indexing a data frame by row name allows partial matching
  ind <- match(nms, rownames(stat.tab))
  if (anyNA(ind)) stop("stat.tab has no row for: ", paste(utils::head(nms[is.na(ind)]), collapse=", "), ".", call. = FALSE)
  if (anyDuplicated(nms) || any(nms %in% rownames(stat.tab)[duplicated(rownames(stat.tab))])){
    stop("stat.tab cannot be aligned to object, because row names are duplicated and in a different order.", call. = FALSE)
  }
  stat.tab[ind,, drop=FALSE]
}
