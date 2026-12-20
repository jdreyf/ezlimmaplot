# each test failed before the bug it describes was fixed
stars <- function(ret){
  txt <- Filter(\(gr) inherits(gr, "text"), ret$gtable$grobs[[which(ret$gtable$layout$name == "matrix")]]$children)[[1]]
  matrix(txt$label == "*", nrow=nrow(ret$mat), dimnames=dimnames(ret$mat))
}
grob_labs <- function(ret, nm) ret$gtable$grobs[[which(ret$gtable$layout$name == nm)]]$label
null_pdf <- function(env=parent.frame()){
  grDevices::pdf(NULL)
  dv <- grDevices::dev.cur()
  do.call(on.exit, list(bquote(grDevices::dev.off(.(dv))), add=TRUE), envir=env)
}
pwy.tab <- function(...) data.frame(NGenes=10, ..., row.names=paste0("p", 1:3))
pw3 <- pwy.tab(A.Direction=c("Down", "Up", "Down"), A.p=c(0.01, 0.02, 0.03), A.FDR=0.03, A.PropUpP05=0.5, A.PropDownP05=0.5)
grp3 <- rep(c("A", "B", "C"), each=2)
ph3 <- data.frame(row.names=colnames(M), grp=grp3)
tab3 <- ezlimma::limma_contrasts(M, grp=grp3, contrast.v=c(AvsB="A-B"))

test_that("multi_heat labels samples correctly if pheno.df is in another order", {
  ret <- multi_heat(tab3, M, ph3[6:1,, drop=FALSE], only.contr.cols=TRUE, name=NA, plot=FALSE)$AvsB
  expect_equal(grob_labs(ret, "col_names"), colnames(ret$mat))
  expect_setequal(colnames(ret$mat), paste0("sample", 1:4))
})

test_that("ezheat keeps the values & asterisks of rows with duplicated names", {
  m <- M[1:3, ]
  rownames(m) <- c("x", "x", "y")
  st <- matrix(1, 3, 6, dimnames=dimnames(m))
  st[2, 4] <- 0
  ret <- ezheat(m, stat.tab=st, sc="none", name=NA, plot=FALSE)
  expect_equal(ret$mat, m)
  expect_equal(unname(which(stars(ret), arr.ind=TRUE)[1, ]), c(2, 4))
  ret <- ezheat(m, sc="none", reorder_rows=TRUE, name=NA, plot=FALSE)
  expect_equal(sort(unname(ret$mat[, 1])), sort(unname(m[, 1])))
})

test_that("multi_heat does not plot only one of the groups compared", {
  tab <- stats::setNames(tab3, sub("^AvsB", "A_vs_Bx", colnames(tab3)))
  expect_warning(ret <- multi_heat(tab, M, ph3, only.contr.cols=TRUE, name=NA, ntop=20, plot=FALSE), "Bx")
  expect_equal(ncol(ret[[1]]$mat), 6)
  # group name contains a separator
  ph.vs <- ph3
  ph.vs$grp <- sub("A", "VSMC", ph3$grp)
  tab <- stats::setNames(tab3, sub("^AvsB", "VSMC_vs_B", colnames(tab3)))
  expect_setequal(colnames(multi_heat(tab, M, ph.vs, only.contr.cols=TRUE, name=NA, plot=FALSE)[[1]]$mat), paste0("sample", 1:4))
  # other separators
  for (sp in c(".vs.", "VS")){
    tab <- stats::setNames(tab3, sub("^AvsB", paste0("A", sp, "B"), colnames(tab3)))
    expect_setequal(colnames(multi_heat(tab, M, ph3, only.contr.cols=TRUE, name=NA, plot=FALSE)[[1]]$mat), paste0("sample", 1:4))
  }
})

test_that("ezvenn does not ignore logfc.cutoff", {
  tab <- data.frame(A.p=c(0.01, 0.01), B.p=c(0.01, 0.5), A.logFC=c(0.1, 3))
  expect_error(ezvenn(tab, p.cutoff=0.05, logfc.cutoff=1, plot=FALSE), "logFC")
})

test_that("p-values of 0 are plotted", {
  null_pdf()
  tab <- data.frame(A.logFC=c(2, 1, -1), A.p=c(0, 0.01, 0.5), B.logFC=1:3, B.p=0.1, row.names=letters[1:3])
  expect_message(vol <- ezvolcano(tab, comparison="A", name=NA, plot=FALSE), "0")
  expect_true(all(is.finite(vol$data$nlg10sig)))
  expect_equal(which.max(vol$data$nlg10sig), 1)
  expect_true(all(is.finite(ggplot2::ggplot_build(vol)$layout$panel_params[[1]]$y.range)))
  vols <- suppressMessages(multi_volcano(tab, same.scale=TRUE, name=NA, plot=FALSE))
  expect_true(all(is.finite(ggplot2::ggplot_build(vols$B)$layout$panel_params[[1]]$y.range)))
  pw0 <- pw3
  pw0$A.p[1] <- 0
  expect_message(dot <- dotplot_pwys(pw0, mixed="exclude"), "0")
  expect_true(all(is.finite(ggplot2::layer_data(dot)$size)))
  expect_message(bar <- barplot_pwys(pw0, prefix.v="A", direction="Down"), "0")
  expect_true(all(is.finite(bar$data$neglog10p)))
})

test_that("comparisons whose names contain Mixed are kept", {
  null_pdf()
  tab <- stats::setNames(pw3, sub("^A", "MixedMealvsFast", colnames(pw3)))
  expect_setequal(dotplot_pwys(tab, mixed="exclude")$data$Comparison, paste0("MixedMealvsFast.", c("Up", "Down")))
  expect_named(bubbleplot_pwys(tab, mixed="exclude"), paste0("MixedMealvsFast.", c("Down", "Up")), ignore.order=TRUE)
  expect_equal(nrow(barplot_pwys(tab)$data), 2)
})

test_that("sif2edgelist drops edges with a missing node", {
  sif <- data.frame(a=c("x", NA, "y"), rel="r", b=c("y", "z", "w"))
  expect_message(el <- sif2edgelist(sif), "missing")
  expect_equal(unname(el), rbind(c("x", "y"), c("w", "y")))
})

test_that("plot_pwy_network counts repeated genes once", {
  ft <- data.frame(row.names=letters[1:4], stat=c(3, 5, 1, 0), sym=LETTERS[1:4])
  g <- edgelist2graph(rbind(c("a", "b"), c("b", "c"), c("c", "d")))
  ret <- plot_pwy_network(ft, list(name="p", description="p", genes=c("a", "b", "b", "c")), g, "stat", "sym", ntop=2, plot=FALSE)
  expect_setequal(ret$gg.pwy |> tidygraph::as_tibble() |> dplyr::pull(name), c("a", "b"))
})

test_that("all samples have a shape with more than 6 groups", {
  null_pdf()
  m8 <- matrix(stats::rnorm(160), ncol=8, dimnames=list(NULL, paste0("s", 1:8)))
  ph <- data.frame(row.names=colnames(m8), grp=c(letters[1:7], "g"), x=1:8)
  expect_no_warning(ret <- multi_covar_pca(m8, ph, name=NA, plot=FALSE))
  shp <- ggplot2::layer_data(ret$x)$shape
  expect_false(anyNA(shp))
  expect_length(unique(shp), 7)
  expect_false(anyNA(ggplot2::layer_data(eztsne(m8, ph, name=NA, shape="grp", perplexity=2, plot=FALSE))$shape))
})

test_that("multi_volcano same.scale uses only the comparisons' columns", {
  tab <- data.frame(x.prevspost.logFC=c(-20, 1, 0.5), x.prevspost.p=c(0.01, 0.1, 0.5), row.names=letters[1:3])
  ret <- multi_volcano(tab, same.scale=TRUE, name=NA, plot=FALSE)[[1]]
  expect_equal(ret$scales$get_scales("y")$limits, c(0, 2))
})

test_that("multi_cor_heat recycles labcols & uses width and height", {
  ph <- data.frame(row.names=colnames(M), score=c(3, 6, 1, 5, 2, 4))
  mc.res <- ezlimma::multi_cor(M, ph)
  expect_true(all(grob_labs(multi_cor_heat(mc.res, M, ph, labcols="", name=NA, plot=FALSE)$score, "col_names") == ""))
  fl <- tempfile()
  multi_cor_heat(mc.res, M, ph, name=fl, width=14, height=10)
  x <- readBin(paste0(fl, ".pdf"), "raw", file.size(paste0(fl, ".pdf")))
  # drop nuls, since the PDF is compressed
  expect_true(grepl("MediaBox [0 0 1008 720]", rawToChar(x[x != 0]), fixed=TRUE, useBytes=TRUE))
  unlink(paste0(fl, ".pdf"))
})

test_that("barplot_pwys handles any prefix", {
  null_pdf()
  for (pr in c("D", "N", "A+B")){
    tab <- stats::setNames(pw3, sub("^A", pr, colnames(pw3)))
    ret <- barplot_pwys(tab, prefix.v=pr, direction=c("Up", "Down"))
    expect_equal(ret$data$neglog10p, -log10(c(0.01, 0.03)))
    expect_equal(ret$data$NGenes, rep("(10)", 2))
  }
})

test_that("dotplot_pwys keeps the order of tab", {
  null_pdf()
  ret <- dotplot_pwys(pw3, mixed="exclude", reorder.rows=FALSE)
  labs <- as.character(ggplot2::ggplot_build(ret)$layout$panel_params[[1]]$y$get_labels())
  expect_equal(rev(labs), paste0("p", 1:3))
  expect_equal(unique(dotplot_pwys(pw3, mixed="exclude", reorder.rows=FALSE, ntop=1)$data$Pwy), "p1")
})

test_that("signif_hist bins match its reference line", {
  null_pdf()
  x.rng <- NULL
  testthat::local_mocked_bindings(abline=function(...) x.rng <<- graphics::par("usr")[1:2], .package="graphics")
  signif_hist(data.frame(p=seq(0, 0.04, length.out=100), FDR=0.04), name=NA)
  expect_equal(x.rng, c(-0.04, 1.04))
})

test_that("plot_by_grp draws dots for a constant feature", {
  null_pdf()
  ret <- plot_by_grp(matrix(0, 1, 6, dimnames=list("g", NULL)), grp=rep(c("a", "b"), each=3), name=NA)
  expect_true(all(ggplot2::layer_data(ret)$binwidth > 0))
})

test_that("plot=FALSE or an error does not overwrite a figure", {
  d <- tempfile()
  dir.create(d)
  f <- file.path(d, c("a.pdf", "b.pdf", "c.pdf", "d.pdf", "e.pdf", "k_dotplot.pdf", "k_bubbleplots.pdf"))
  for (i in f) writeLines("keep", i)
  ph <- data.frame(row.names=colnames(M), score=c(3, 6, 1, 5, 2, 4))
  multi_volcano(res.df, name=file.path(d, "a"), plot=FALSE)
  multi_cor_heat(ezlimma::multi_cor(M, ph), M, ph, name=file.path(d, "b"), plot=FALSE)
  ezpca(M, pheno, name=file.path(d, "c"), plot=FALSE)
  eztsne(M, pheno, name=file.path(d, "d"), plot=FALSE)
  multi_covar_pca(M, pheno, name=file.path(d, "e"), covars="tissue", plot=FALSE)
  expect_error(dotplot_pwys(pw3, mixed="exclude", cut.sig=1e-8, name=file.path(d, "k")))
  expect_error(bubbleplot_pwys(pw3, mixed="exclude", cut.sig=1e-8, name=file.path(d, "k")))
  for (i in f) expect_equal(readLines(i, warn=FALSE), "keep", info=basename(i))
  unlink(f)
})

test_that("ezvolcano can save to another folder", {
  d <- tempfile()
  dir.create(d)
  suppressMessages(ezvolcano(res.df, comparison="First3", name=file.path(d, "volcano")))
  expect_true(file.exists(file.path(d, "First3_volcano.png")))
  unlink(file.path(d, "First3_volcano.png"))
})

test_that("pathway plots work with one pathway, which has no FDR", {
  null_pdf()
  one <- pw3[1, setdiff(colnames(pw3), "A.FDR")]
  expect_equal(dotplot_pwys(one, mixed="exclude")$data$Pwy, "p1")
  expect_error(dotplot_pwys(one, mixed="exclude", type.sig="FDR"), "FDR")
})

test_that("pivot_roast_longer allows any order of direction.v", {
  tab <- cbind(pw3, A.Mixed.p=0.1, A.Mixed.FDR=0.1)
  a <- pivot_roast_longer(tab, "A", c("Mixed", "Up"))
  b <- pivot_roast_longer(tab, "A", c("Up", "Mixed"))
  expect_equal(as.data.frame(a[order(a$Comparison, a$Pwy), ]), as.data.frame(b[order(b$Comparison, b$Pwy), ]), ignore_attr=TRUE)
})

test_that("multi_heat passes fontsize_base", {
  ret <- multi_heat(tab3, M, ph3, fontsize_base=6, name=NA, plot=FALSE)[[1]]
  ref <- ezheat(M, pheno.df=ph3, fontsize_base=6, name=NA, plot=FALSE)
  expect_equal(ret$gtable$grobs[[1]]$gp$fontsize, ref$gtable$grobs[[1]]$gp$fontsize)
})

test_that("heatmaps allow one row & constant rows", {
  expect_equal(dim(multi_heat(tab3, M, ph3, ntop=1, name=NA, plot=FALSE)[[1]]$mat), c(1, 6))
  expect_equal(dim(ezheat(M[, 1, drop=FALSE], sc="none", reorder_cols=TRUE, name=NA, plot=FALSE)$mat), c(100, 1))
  m <- M[1:4, ]
  m[2, ] <- 0
  ret <- ezheat(m, sc="z", reorder_rows=TRUE, name=NA, plot=FALSE)$mat
  expect_equal(unname(ret["gene2", ]), rep(0, 6))
  expect_equal(ret["gene1", ], scale(m[1, ])[, 1])
})

test_that("prune_mat handles missing labels", {
  labs <- stats::setNames(c("a", rep("---", 4)), rownames(M)[1:5])
  expect_equal(prune_mat(M[1:5, ], labs, unique.rows=TRUE, verbose=FALSE), labs)
  expect_equal(prune_mat(M[1:5, ], labs, unique.rows=TRUE, only.labrows=TRUE, verbose=FALSE), labs[1])
  labs[2] <- "a"
  expect_equal(prune_mat(M[1:5, ], labs, unique.rows=TRUE, verbose=FALSE), labs[-2])
})

test_that("stat.tab must have all rows, without partial matching", {
  st <- as.data.frame(matrix(0, 1, 6, dimnames=list("gene10", colnames(M))))
  expect_error(ezheat(M["gene1",, drop=FALSE], stat.tab=st, name=NA, plot=FALSE), "row")
})

test_that("eztsne allows column names that are not valid R names", {
  null_pdf()
  expect_no_error(eztsne(M, data.frame(`my grp`=grp, row.names=colnames(M), check.names=FALSE), color="my grp", name=NA))
})

test_that("multi_heat & multi_cor_heat allow missing labrows", {
  lr <- stats::setNames(rownames(M), rownames(M))
  lr[3] <- NA
  expect_no_error(multi_heat(tab3, M, ph3, labrows=lr, name=NA, plot=FALSE))
  expect_error(multi_heat(tab3, M, ph3, labrows=unname(lr), name=NA, plot=FALSE), "names")
  ph <- data.frame(row.names=colnames(M), score=c(3, 6, 1, 5, 2, 4))
  expect_no_error(multi_cor_heat(ezlimma::multi_cor(M, ph), M, ph, labrows=lr, name=NA, plot=FALSE))
})

test_that("signif_hist allows other columns with a separator & missing p-values", {
  null_pdf()
  tab <- data.frame(p=c(NA, seq(0, 1, length.out=50)), FDR=1, Gene.Symbol="a")
  expect_no_error(suppressMessages(signif_hist(tab, name=NA)))
  expect_no_error(suppressMessages(signif_hist(tab, pi0=TRUE, name=NA)))
})

test_that("volcano axes ignore missing values", {
  tab <- rbind(res.df[1:5, ], NA)
  ret <- ezvolcano(tab, comparison="First3", name=NA, plot=FALSE)
  expect_equal(ret$scales$get_scales("x")$limits, c(-1, 1)*max(abs(res.df$First3.logFC[1:5])))
  ret <- multi_volcano(tab, same.scale=TRUE, name=NA, plot=FALSE)[[1]]
  expect_false(anyNA(ret$scales$get_scales("y")$limits))
})

test_that("ezpca has a clear error with one complete feature", {
  m <- M[1:3, ]
  m[2:3, 1] <- NA
  expect_error(ezpca(m, pheno, name=NA, plot=FALSE), "at least 2 rows")
})
