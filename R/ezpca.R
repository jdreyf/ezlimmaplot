#' PCA plot of top two components
#'
#' PCA plot of top two principal components using \code{ggplot2}.
#'
#' @param alpha Transparency, passed to \code{\link[ggplot2]{geom_point}}.
#' @param all.size Passed to \code{\link[ggplot2]{geom_point}} \code{size} parameter to give size for all points without
#' appearing in legend. \code{ggplot2} default is size=2.
#' @param facet A formula with columns in \code{pheno.df} to facet by.
#' @param title Title text; suppressed if it is \code{NULL}.
#' @param subtitle Subtitle text; suppressed if it is \code{NULL} or \code{title} is \code{NULL}. If you'd like a
#' \code{subtitle} but no \code{title}, set \code{title = ""}.
#' @param rm.leg.title Logical indicating if legend title should be removed.
#' @param labels Logical, should sample labels be added next to points?
#' @param manual.color Vector passed to \code{\link[ggplot2:scale_manual]{scale_colour_manual}} for creating a
#' discrete color scale. Vector length should be equal to number of levels in mapped variable.
#' @param manual.shape Vector passed to \code{\link[ggplot2:scale_manual]{scale_shape_manual}} for creating a
#' discrete color scale. Vector length should be equal to number of levels in mapped variable.
#' @param ellipses Logical; should probability ellipses be drawn?
#' @inheritParams ezheat
#' @param ... Named arguments giving column names (as strings) in \code{pheno.df} to map to additional
#' \code{ggplot2} aesthetics, e.g. \code{colour="group"}, \code{shape="treatment"}.
#' @details PCA is calculated with \code{\link[stats]{prcomp}}. \code{object} must have colnames, and if \code{pheno.df}
#' is given, it is checked that \code{colnames(object)==rownames(pheno.df)}.
#' @return Invisibly, a \code{ggplot} object. Its \code{data} element contains the first two principal components
#' appended to \code{pheno.df}.
#' @export

ezpca <- function(object, pheno.df=NULL, name="pca", alpha=1, all.size=NULL, facet=NULL, title=NULL, subtitle=NULL,
                  rm.leg.title=FALSE, labels=FALSE, manual.color = NULL, manual.shape = NULL, ellipses=FALSE,
                  plot=TRUE, ...){
  stopifnot(limma::isNumeric(object), ncol(object) > 0, !is.null(colnames(object)), is.logical(plot))
  rows.ok <- rowSums(is.na(object))==0
  if (sum(rows.ok) < 2) stop("PCA needs at least 2 rows of object without NAs.", call. = FALSE)

  pca <- stats::prcomp(t(object[rows.ok,, drop=FALSE]), scale. = FALSE)
  pve <- signif(summary(pca)$importance["Proportion of Variance", 1:2]*100, 2)

  if (!is.null(pheno.df)){
    stopifnot(ncol(object)==nrow(pheno.df), colnames(object)==rownames(pheno.df))
    dat <- data.frame(pca$x[rownames(pheno.df), 1:2], pheno.df, check.names = FALSE)
    dat$row_names <- rownames(pheno.df)
  } else {
    dat <- data.frame(pca$x[colnames(object), 1:2], check.names = FALSE)
    dat$row_names <- colnames(object)
  }

  # to determine width of PDF, accounting for label annotations
  dots <- list(...)
  if (is.null(names(dots))){
    n <- 0
  } else {
    chars <- vector("list", 2*length(dots))
    for (i in seq_along(dots)){
      chars[[2*i]] <- dots[[i]]
      # want length of longest element, but dots[[i]] can be an expression not in colnames(dat)
      # then don't parse & ignore length
      chars[[2*i-1]] <- ifelse(dots[[i]] %in% colnames(dat), yes=as.character(dat[, dots[[i]] ]), no="")
    }
    n <- max(nchar(unlist(chars)), na.rm = TRUE)
  }

  width <- 7 + n/12
  if (plot && !is.na(name)){
    grDevices::pdf(paste0(name, ".pdf"), width = width, height = 7)
    on.exit(grDevices::dev.off())
  }

  # need to set alpha/all.size in geom_point, else it appears in legend
  # aes_string() is superseded; build the mapping with the .data pronoun instead, since the
  # aesthetics in ... are column names passed in as strings (e.g. color="group")
  aes.args <- c(list(x="PC1", y="PC2"), dots)
  mapping <- do.call(ggplot2::aes, lapply(aes.args, function(v) rlang::expr(.data[[!!v]])))
  qp <- ggplot2::ggplot(dat, mapping=mapping) + ggplot2::theme_bw()
  if (!is.null(all.size)){
    qp <- qp + ggplot2::geom_point(size=all.size, alpha=alpha)
  } else {
    qp <- qp + ggplot2::geom_point(alpha=alpha)
  }
  if (!is.null(facet)){ qp <- qp + ggplot2::facet_grid(facet) }
  qp <- qp + ggplot2::xlab(paste0("PC1 (", pve[1], "%)")) + ggplot2::ylab(paste0("PC2 (", pve[2], "%)", sep=""))
  if (rm.leg.title){ qp <- qp + ggplot2::theme(legend.title=ggplot2::element_blank()) }
  if (!is.null(title)){ qp <- qp + ggplot2::ggtitle(label=title, subtitle=subtitle) }

  if (labels){
    qp <- qp + ggrepel::geom_text_repel(data=dat, mapping=ggplot2::aes(x=PC1, y=PC2, label=row_names),
                                  size=2, show.legend = FALSE)
  }

  if (!is.null(manual.color)) qp <- qp + ggplot2::scale_colour_manual(values = manual.color)
  if (!is.null(manual.shape)) qp <- qp + ggplot2::scale_shape_manual(values = manual.shape) else qp <- add_shapes(qp, dat=dat, shape=dots[["shape"]])
  if (ellipses) qp <- qp + ggplot2::stat_ellipse()

  if (plot) graphics::plot(qp)
  return(invisible(qp))
}
