test_that("non vdiffr multiple heatmap", {
  pheno2.num <- apply(pheno2, 2, FUN=\(xx) as.numeric(as.factor(xx))) |>
    data.frame()
  pheno2.num[1, 1] <- NA
  rownames(pheno2.num) <- rownames(pheno2)
  mc.res <- ezlimma::multi_cor(M, pheno2.num)
  expect_silent(mch <- multi_cor_heat(tab=mc.res, object = M, pheno.tab = pheno2.num, p.thresh = 0.1, plot=FALSE))
  expect_true("gene1" %in% rownames(mch$grp$mat))
})

test_that("plots by default", {
  ph <- data.frame(row.names=colnames(M), score=c(3, 6, 1, 5, 2, 4), score2=c(5, 1, 4, 2, 6, 3))
  mc.res <- ezlimma::multi_cor(M, ph)
  fl <- tempfile()
  ret <- multi_cor_heat(mc.res, M, ph, name=fl)
  expect_named(ret, c("score", "score2"))
  # one page per phenotype
  pdf.txt <- readLines(paste0(fl, ".pdf"), warn=FALSE)
  expect_equal(sum(grepl("/Type /Page ", pdf.txt, useBytes=TRUE)), 2)
  unlink(paste0(fl, ".pdf"))
})

test_that("labrows can be one recycled value", {
  ph <- data.frame(row.names=colnames(M), score=c(3, 6, 1, 5, 2, 4))
  mc.res <- ezlimma::multi_cor(M, ph)
  ret <- multi_cor_heat(mc.res, M, ph, labrows="", name=NA, plot=FALSE)
  expect_true(all(ret$score$gtable$grobs[[which(ret$score$gtable$layout$name == "row_names")]]$label == ""))
})
