# verified by eye that these match ezvenn figs; diff is main title

test_that("vdiffr", {
  pref <- list(alone=names(contr.v)[1:2], all=names(contr.v))

  mv.fn <- function() ret <- multi_venn(res.df, prefix.lst = pref[2], p.cutoff = 0.05, name="tmp")
  expect_doppelganger_local("mvenn", mv.fn)

  mv.fn2 <- function() ret <- multi_venn(res.df, prefix.lst = pref[2], p.cutoff = 0.05, logfc.cutoff = 1, name="tmp")
  expect_doppelganger_local("mvenn2", mv.fn2)

  res2 <- res.df[,-grep("logFC$", colnames(res.df))]
  mv.fn3 <- function() ret <- multi_venn(res2, prefix.lst = pref[2], p.cutoff = 0.05, name="tmp")
  expect_doppelganger_local("mvenn_noLFC", mv.fn3)

  mv.fn4 <- function() ret <- multi_venn(res2, prefix.lst = pref[2], fdr.cutoff = 0.01, name="tmp")
  expect_doppelganger_local("mvenn_noLFC2", mv.fn4)
})

test_that("non vdiffr multi_venn", {
  pref <- list(alone=names(contr.v)[1:2], all=names(contr.v))

  #One of p.cutoff or fdr.cutoff must be given
  expect_error(multi_venn(res.df, prefix.lst = pref, prefix.lst = pref))

  mv <- multi_venn(tab=res.df, prefix.lst = pref, p.cutoff = 0.05, name="tmp")
  ezv <- ezvenn(tab=res.df, p.cutoff = 0.05, name="tmp")
  #row names differ in ties
  expect_equal(as.numeric(rowSums(abs(mv))), as.numeric(rowSums(abs(ezv))))
  expect_equal(mv[rownames(ezv),], ezv)

  mv <- multi_venn(res.df, prefix.lst = pref, p.cutoff = 0.05, logfc.cutoff = 1, name="tmp")
  ezv <- ezvenn(tab=res.df, p.cutoff = 0.05, logfc.cutoff = 1, name="tmp")
  expect_equal(as.numeric(rowSums(abs(mv))), as.numeric(rowSums(abs(ezv))))
  expect_equal(mv[rownames(ezv),], ezv)

  mv <- multi_venn(res.df, prefix.lst = pref, p.cutoff = 0.05, logfc.cutoff = 1, name="tmp")
  ezv <- ezvenn(tab=res.df, p.cutoff = 0.05, logfc.cutoff = 1, name="tmp")
  expect_equal(as.numeric(rowSums(abs(mv))), as.numeric(rowSums(abs(ezv))))
  expect_equal(mv[rownames(ezv),], ezv)

  mv <- multi_venn(tab=res.df, prefix.lst = pref[2], p.cutoff = 0.05, name="tmp")
  ezv <- ezvenn(tab=res.df, p.cutoff = 0.05, name="tmp")
  expect_equal(ezv, mv)
  mv <- multi_venn(tab=res.df, prefix.lst = pref[1], p.cutoff = 0.05, name="tmp")
  ezv <- ezvenn(tab=res.df[1:10], p.cutoff = 0.05, name="tmp")
  expect_equal(ezv, mv)

  mv <- multi_venn(tab=res.df, prefix.lst = pref[2], fdr.cutoff = 0.05, name="tmp")
  ezv <- ezvenn(tab=res.df, fdr.cutoff = 0.05, name="tmp")
  expect_equal(ezv, mv)
  mv <- multi_venn(tab=res.df, prefix.lst = pref[1], fdr.cutoff = 0.05, name="tmp")
  ezv <- ezvenn(tab=res.df[1:10], fdr.cutoff = 0.05, name="tmp")
  expect_equal(ezv, mv)
})

test_that("sets with one prefix keep their column", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  pref <- list(c("First3", "Last3"), "Last3vsFirst3")
  ezv <- ezvenn(res.df, p.cutoff=0.05, plot=FALSE)
  for (pl in list(pref, rev(pref), as.list(names(contr.v)))){
    mv <- multi_venn(res.df, prefix.lst=pl, p.cutoff=0.05, name=NA)
    expect_equal(mv[rownames(ezv), colnames(ezv)], ezv)
  }
  expect_equal(colnames(multi_venn(res.df, prefix.lst=pref[2], p.cutoff=0.05, name=NA)), "Last3vsFirst3.sig")
})

test_that("main.v can be given with named prefix.lst", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  pref <- list(a=c("First3", "Last3"), b=c("Last3", "Last3vsFirst3"))
  expect_no_error(multi_venn(res.df, prefix.lst=pref, main.v=c("A", "B"), p.cutoff=0.05, name=NA))
})
