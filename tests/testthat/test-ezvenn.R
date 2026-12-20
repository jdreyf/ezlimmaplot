test_that("non vdiffr", {
  #One of p.cutoff or fdr.cutoff must be given
  expect_error(ezvenn(res.df, plot=FALSE))

  ezv <- ezvenn(res.df, p.cutoff = 0.05, plot=FALSE)
  expect_equal(as.numeric(ezv["gene1",]), c(1,0,-1))

  ezv <- ezvenn(res.df, p.cutoff = 0.05, logfc.cutoff = 1, plot=FALSE)
  expect_equal(sum(abs(ezv)), 2)
  expect_equal(as.numeric(ezv["gene1",]), c(1,0,-1))

  ezv <- ezvenn(res.df, fdr.cutoff = 0.01, plot=FALSE)
  expect_equal(sum(abs(ezv)), 2)
  expect_equal(as.numeric(ezv["gene1",]), c(1,0,-1))
})

test_that("vdiffr", {
  ezv.fn <- function() ret <- ezvenn(res.df, p.cutoff = 0.05, name=NA)
  expect_doppelganger_local("venn", ezv.fn)

  ezv.fn2 <- function() ret <- ezvenn(res.df, p.cutoff = 0.05, logfc.cutoff = 1, name=NA)
  expect_doppelganger_local("venn2", ezv.fn2)

  res2 <- res.df[,-grep("logFC$", colnames(res.df))]
  ezv.fn3 <- function() ret <- ezvenn(res2, p.cutoff = 0.05, name=NA)
  expect_doppelganger_local("venn_noLFC", ezv.fn3)

  ezv.fn4 <- function() ret <- ezvenn(res2, fdr.cutoff = 0.01, name=NA)
  expect_doppelganger_local("venn_noLFC2", ezv.fn4)
})

test_that("one prefix returns one column", {
  for (tab in list(res.df, res.df[, -grep("logFC$", colnames(res.df))])){
    ezv <- ezvenn(tab, prefix.v="First3", p.cutoff=0.05, plot=FALSE)
    expect_equal(dim(ezv), c(nrow(res.df), 1))
    expect_equal(colnames(ezv), "First3.sig")
    expect_setequal(rownames(ezv)[ezv[, 1] != 0], rownames(res.df)[res.df$First3.p < 0.05])
  }
})
