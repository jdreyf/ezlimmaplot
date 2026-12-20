pwys <- data.frame(NGenes=5:8, A.Direction=c("Up", "Up", "Down", "Down"), A.p=c(0.04, 0.01, 0.02, 0.03), A.FDR=0.04, A.PropUpP05=0.5,
                   A.PropDownP05=0.4, row.names=paste0("GOBP_REGULATION_OF_", c("X", "Y", "Z", "W")))
labs0 <- stats::setNames(c("GOBP REG", "GOBP REG (2)", "GOBP REG (3)", "GOBP REG (4)"), rownames(pwys))
axis_labs <- function(ggp) ggplot2::ggplot_build(ggp)$layout$panel_params[[1]]$y$get_labels() |> as.character()

test_that("labels are distinct", {
  expect_equal(shorten_pwy_nms(rownames(pwys), size=8), labs0)
  expect_equal(unname(shorten_pwy_nms(c("a_b", "c"))), c("a b", "c"))
  expect_false(any(duplicated(shorten_pwy_nms(c("a_b", "a b", "a b (2)")))))
})

test_that("pathways with the same shortened name are all plotted with the right values", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  bar <- barplot_pwys(pwys, prefix.v="A", direction="Up", pwys_nm_size=8)
  expect_equal(as.character(bar$data$Pathway), rownames(pwys)[2:1])
  expect_equal(bar$data$neglog10p, -log10(c(0.01, 0.04)))
  # plotted from bottom to top, so most significant is last
  expect_equal(axis_labs(bar), unname(labs0[1:2]))

  dot <- dotplot_pwys(pwys, prefix.v="A", pwys_nm_size=8, mixed="exclude")
  expect_setequal(dot$data$Pwy, rownames(pwys))
  expect_equal(axis_labs(dot), unname(labs0[rev(rownames(pwys)[c(2, 3, 4, 1)])]))

  bub <- bubbleplot_pwys(pwys, prefix.v="A", pwys_nm_size=8, mixed="exclude")
  expect_setequal(bub$A.Up$data$Pwy, rownames(pwys)[1:2])
  expect_setequal(axis_labs(bub$A.Down), unname(labs0[3:4]))
})
