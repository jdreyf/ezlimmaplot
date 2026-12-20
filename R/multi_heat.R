#' Plot one heatmap per comparison
#'
#' Plot one heatmap per comparison with \code{ezheat}, where features in \code{object} are reordered per comparison
#' using \code{tab}.
#'
#' @param only.contr.cols Logical; only include samples involved in each comparison? Otherwise shows all samples in all comparisons to
#' information content.
#' @param grp.var Character; name of group variable in \code{pheno.df} to select samples if \code{only.contr.cols} is true.
#' @inheritParams ezheat
#' @inheritParams ezvenn
#' @details \code{rownames(tab)} and \code{rownames(object)} should overlap, \code{labrows} should correspond to \code{object}
#' and some \code{colnames(tab)} should end in \code{.p}, so they can be identified. If \code{only.contr.cols}, comparisons are parsed from
#' p-value columns, whose names should include \code{vs}.
#'
#' To prevent this function from being called with an unnamed \code{labrows} that corresponds to \code{tab} instead of \code{object},
#' which is incorrect, if \code{labrows} is not \code{names(object)} (the default) then it must be named.
#' @export

multi_heat <- function(tab, object, pheno.df=NULL, labrows=rownames(object), labcols=colnames(object),
                       main="Log2 Expression", name="heats", sc="ctr", clip=NA, color.v=NULL,
                       unique.rows=FALSE, only.labrows=FALSE, only.contr.cols=FALSE, grp.var="grp", ntop=50, stat.tab = NULL,
                       cutoff = 0.05, reorder_rows=TRUE, reorder_cols=FALSE,
                       fontsize_base = 10, fontsize_row=fontsize_base, fontsize_col=fontsize_base,
                       na.lab=c("---", ""), plot=TRUE, width=7, height=7, verbose=FALSE){
  # name recycled value, since labrows must be named if it's not rownames(object)
  if (length(labrows)==1) labrows <- stats::setNames(rep(x=labrows, nrow(object)), nm=rownames(object))
  stopifnot(length(labrows)==nrow(object), names(labrows)==rownames(object))
  # labrows can have NAs
  if (isTRUE(all(labrows == rownames(object)))) names(labrows) <- rownames(object) else stopifnot(!is.null(names(labrows)))

  p.cols <- grep(paste0("\\.p$"), colnames(tab), value=TRUE)
  contr.names <- sub(paste0("\\.(p)$"), "", p.cols)

  stopifnot(length(intersect(rownames(tab), rownames(object))) > 1, length(p.cols) > 0)
  rows.int <- intersect(rownames(object), rownames(tab))
  tab <- tab[rows.int,, drop=FALSE]
  object <- object[rows.int,, drop=FALSE]
  labrows <- labrows[rows.int]

  # align to all columns of object before they are subset or reordered; ezheat then matches them by name
  if (!is.null(stat.tab)) stat.tab <- align_stat_tab(stat.tab=stat.tab, object=object)

  ret.lst <- list()
  for (contr in contr.names){
    main.tmp <- paste(main, contr)
    p.col <- paste0(contr, ".p")
    rows.tmp <- rownames(tab)[order(tab[,p.col])]
    object.tmp <- object[rows.tmp,, drop=FALSE]
    labrows.tmp <- labrows[rows.tmp]
    if (only.contr.cols){
      # use other separators only if needed, since group names such as VSMC can contain them
      for (patt in c("(_|)vs(_|)", "[_.](vs|VS|Vs)[_.]", "[_.]?(vs|VS|Vs)[_.]?")){
        grps.tmp <- unlist(strsplit(contr, split=patt))
        if (length(grps.tmp) > 1 && all(tolower(grps.tmp) %in% tolower(pheno.df[[grp.var]]))) break
      }
      cols.tmp <- pheno.df %>% dplyr::filter(!!rlang::sym(grp.var) %>% tolower() %in% tolower(grps.tmp)) %>%
        rownames()
      grps.miss <- grps.tmp[!(tolower(grps.tmp) %in% tolower(pheno.df[[grp.var]]))]
      if (length(cols.tmp) > 0 && length(grps.miss) > 0){
        warning("only.contr.cols is true but ", paste(grps.miss, collapse=", "), " from ", contr, " not in pheno.df[,", grp.var,
                "]; so all columns plotted.", call. = FALSE)
        cols.tmp <- rownames(pheno.df)
      }
      if (length(cols.tmp) == 0){
        message(paste0("only.contr.cols is true but no parts of ", contr, " matched pheno.df[,", grp.var, "]; so all columns plotted."))
        cols.tmp <- rownames(pheno.df)
      }
      # intersect appears to keep order of first input; labrows might be distinct from colnames(object), so shouldn't intersect
      if (length(labcols) == ncol(object)){
        labcols.tmp <- labcols[match(cols.tmp, colnames(object))]
      } else {
        labcols.tmp <- labcols
      }
      object.tmp <- object.tmp[, cols.tmp, drop=FALSE]
      pheno.tmp <- pheno.df[cols.tmp,, drop=FALSE]
    } else {
      pheno.tmp <- pheno.df
      labcols.tmp <- labcols
    }

    ret.lst[[contr]] <- ezheat(object=object.tmp, labrows=labrows.tmp, pheno.df=pheno.tmp, main=main.tmp, sc=sc, clip=clip,
                               color.v=color.v, unique.rows=unique.rows, only.labrows=only.labrows, ntop=ntop,
                               stat.tab = stat.tab, cutoff = cutoff, labcols=labcols.tmp, reorder_rows=reorder_rows,
                               reorder_cols=reorder_cols, fontsize_base=fontsize_base, fontsize_row=fontsize_row, fontsize_col=fontsize_col,
                               na.lab=na.lab, plot=FALSE, verbose=verbose, name=NA)
  }
  if (plot){
    if (!is.na(name)) {
      grDevices::pdf(paste0(name, ".pdf"), width = width, height = height)
      on.exit(grDevices::dev.off())
    }
    for (contr in contr.names){
      grid::grid.newpage()
      grid::grid.draw(ret.lst[[contr]]$gtable)
    }
  }
  return(invisible(ret.lst))
}
