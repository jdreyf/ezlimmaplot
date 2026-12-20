test_that("plot man non-vdiffr", {
  pm <- plot_man(E=grp, M=M[1,,drop=FALSE], Y=pheno$covar_num, ylab = "Covar", name="Rplots")
  # test pm$data: To check the location of the point
  expect_equal(pm$data["sample4", "Exprs"], M["gene1", "sample4"])
  # test pm$data
  expect_equal(as.character(pm$data["sample4", "Exposure"]), pheno["sample4", "grp"])
  expect_equal(pm$labels$x, "Log2 abundance")
  expect_equal(pm$labels$y, "Covar")
  expect_equal(pm$labels$title, row.names(M[1,,drop=FALSE]))
  expect_equal(row.names(pm$data), colnames(M[1,,drop=FALSE]))
  expect_equal(pm$data$Outcome, pheno$covar_num)
  expect_equal(as.character(pm$data$Exposure), grp)

  #test for different labels and title
  pm <- plot_man(E=grp, M=M[1,,drop=FALSE], Y=pheno$covar_num, xlab = "Covar", main.v="MyTitle", name="Rplots")
  expect_equal(pm$labels$title, "MyTitle")
  expect_equal(pm$labels$x, "Covar")

  #test for E>2	and color
  pm <- plot_man(E=c("A1","A1","B2","B2","C3","C3"), M=M[1,,drop=FALSE], Y=pheno$covar_num, manual.color=c("red","orange","cyan"), name="Rplots")
  p.obj <- ggplot_build(pm)
  expect_equal(as.character(p.obj$data[[1]]$colour), c("red","red","orange","orange","cyan","cyan"))
  expect_equal(as.character(pm$data$Exposure), c("A1","A1","B2","B2","C3","C3"))

  #test for manual.color list not matching with factors in E
  expect_error(plot_man(E=c("A1","A1","B2","B2","C3","C3"), M=M[1,,drop=FALSE], Y=pheno$covar_num, manual.color=c("red","orange"), name="Rplots"))
})

test_that("plot man vdiffr", {
  pm <- function() plot_man(E=grp, M=M[1,,drop=FALSE], Y=pheno$covar_num, ylab = "Covar", name=NA)
  expect_doppelganger_local("g1", pm)
})


test_that("numeric 0/1 exposure gets a regression line per group", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  E <- stats::setNames(c(0, 0, 0, 1, 1, 1), colnames(M))
  Y <- stats::setNames(pheno$covar_num, colnames(M))
  pm <- plot_man(E=E, M=M[1,,drop=FALSE], Y=Y, name=NA)
  expect_length(unique(ggplot2::layer_data(pm, 2)$group), 2)
  pm <- plot_man(E=E, M=M[1,,drop=FALSE], Y=Y, name=NA, manual.color=c("red", "blue"))
  expect_setequal(ggplot2::layer_data(pm, 1)$colour, c("red", "blue"))
  # continuous exposure stays continuous
  # ggplot2 warns that a continuous color has one regression line
  pm <- suppressWarnings(plot_man(E=stats::setNames(1:6, colnames(M)), M=M[1,,drop=FALSE], Y=Y, name=NA))
  expect_true(is.numeric(pm$data$Exposure))
})
