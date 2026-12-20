# samples with an asterisk in any row
star_cols <- function(ret){
  txt <- Filter(\(gr) inherits(gr, "text"), ret$gtable$grobs[[which(ret$gtable$layout$name == "matrix")]]$children)[[1]]
  stars <- matrix(txt$label == "*", nrow=nrow(ret$mat), ncol=ncol(ret$mat), dimnames=dimnames(ret$mat))
  stars
}
# only gene2 in sample1 & gene5 in sample4 are significant
stat0 <- matrix(1, nrow=nrow(M), ncol=ncol(M), dimnames=dimnames(M))
stat0["gene2", "sample1"] <- stat0["gene5", "sample4"] <- 0
expect_stars <- function(ret, stat=stat0){
  expect_equal(star_cols(ret), stat[rownames(ret$mat), colnames(ret$mat), drop=FALSE] < 0.05)
}

test_that("asterisks follow samples when ezheat reorders", {
  ret <- ezheat(M, stat.tab=stat0, reorder_rows=TRUE, reorder_cols=TRUE, name=NA, plot=FALSE)
  # test is only informative if the columns moved
  expect_false(identical(colnames(ret$mat), colnames(M)))
  expect_stars(ret)
  expect_equal(sum(star_cols(ret)), 2)

  # stat.tab in another order & with extra columns is matched by name
  ret <- ezheat(M, stat.tab=cbind(extra=0, stat0[, 6:1]), name=NA, plot=FALSE)
  expect_stars(ret)
})

test_that("stat.tab without matching names uses column order with a warning", {
  stat1 <- stat0
  colnames(stat1) <- paste0(colnames(M), ".p")
  expect_warning(ret <- ezheat(M, stat.tab=stat1, reorder_cols=TRUE, name=NA, plot=FALSE), "same order")
  expect_false(identical(colnames(ret$mat), colnames(M)))
  expect_stars(ret)
  expect_error(ezheat(M, stat.tab=stat1[, 1:5], name=NA, plot=FALSE), "cannot be aligned")
})

test_that("asterisks follow samples in multi_cor_heat, which sorts samples by phenotype", {
  ph <- data.frame(row.names=colnames(M), score=c(3, 6, 1, NA, 2, 4), score2=c(5, 1, 4, 2, 6, 3))
  mc.res <- ezlimma::multi_cor(M, ph)
  ret <- multi_cor_heat(mc.res, M, ph, stat.tab=stat0, ntop=100, name=NA, plot=FALSE)
  expect_equal(colnames(ret$score$mat), paste0("sample", c(3, 5, 1, 6, 2)))
  expect_stars(ret$score)
  expect_stars(ret$score2)
  # one warning, instead of one per phenotype
  stat1 <- stat0
  colnames(stat1) <- NULL
  w <- testthat::capture_warnings(ret <- multi_cor_heat(mc.res, M, ph, stat.tab=stat1, ntop=100, name=NA, plot=FALSE))
  expect_length(w, 1)
  expect_stars(ret$score)
})

test_that("asterisks follow samples in multi_heat with only.contr.cols", {
  grp3 <- rep(c("A", "B", "C"), each=2)
  ph <- data.frame(row.names=colnames(M), grp=grp3)
  tab <- ezlimma::limma_contrasts(M, grp=grp3, contrast.v=c(CvsB="C-B"))
  ret <- multi_heat(tab, M, ph, only.contr.cols=TRUE, stat.tab=stat0, ntop=100, reorder_cols=TRUE, name=NA, plot=FALSE)
  expect_setequal(colnames(ret$CvsB$mat), paste0("sample", 3:6))
  expect_stars(ret$CvsB)
})
