test_that("contrast_by_region() averages the rows of a region within each draw, and keeps the counts", {
  skip_on_cran()
  d <- sim_data()
  d$trt <- as.numeric(d$x3 > 0)
  d$site <- factor(rep(c("n", "s", "w"), 50))
  d$y[c(4, 9)] <- NA
  fit <- fit_interaction(y ~ trt + x1 + site, d, n_trees = 8, chains = 2, cores = 1, warmup = 40, draws = 20)
  used <- d[-c(4, 9), ]
  for (center in c(TRUE, FALSE)) {
    delta <- contrast_treatment(fit, "trt", center)
    r <- contrast_by_region(fit, "trt", "x1", d, breaks = c(-10, 0), group = "g", center = center, level = 0.8)
    low <- apply(delta[used$x1 <= 0, ], 2, mean)
    expect_equal(r$contrast, c(NA, mean(low), mean(delta[used$x1 > 0, ])))
    expect_equal(c(r$lower[2], r$upper[2]), quantile(low, c(0.1, 0.9), names = FALSE))
  }
  counts <- treatment_support(fit, "trt", "x1", d, breaks = c(-10, 0), group = "g")
  for (name in names(counts)) expect_identical(r[[name]], counts[[name]])
  expect_output(print(r), "80% posterior intervals")
  expect_output(print(r), "No rows in at least one arm: up to -10")
  by_site <- contrast_by_region(fit, "trt", "site", d)
  expect_equal(by_site$contrast[2], mean(contrast_treatment(fit, "trt")[used$site == "s", ]))

  # the plot draws the numbers of the table, and leaves an empty region empty
  p <- plot(r)
  points <- ggplot2::layer_data(p, 3)
  expect_equal(points$y, r$contrast[2:3])
  expect_equal(as.numeric(points$x), 2:3)
  expect_equal(points$shape, c(16, 16))
  one_arm <- structure(r, row.names = 1:3)
  one_arm$rows_1[3] <- 0L
  expect_equal(ggplot2::layer_data(plot(one_arm), 3)$shape, c(16, 21))
  expect_match(ggplot2::get_labs(plot(one_arm))$subtitle, "Hollow")
  bars <- ggplot2::layer_data(p, 4)
  expect_equal(sort(bars$ymax), sort(c(r$rows_0, r$rows_1)))
  expect_error(plot(r[1:2, 1:3]), "whole result")

  fit$trees <- NULL
  expect_error(contrast_by_region(fit, "trt", "x1", d), "keep_trees")
  expect_error(contrast_by_region(fit, "trt", "x1", d, level = 95), "level")
})
