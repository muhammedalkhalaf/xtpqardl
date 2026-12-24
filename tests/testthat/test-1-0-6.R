make <- function() {
  set.seed(8)
  do.call(rbind, lapply(1:5, function(i) {
    x <- cumsum(rnorm(60))
    y <- numeric(60)
    for (t in 2:60) y[t] <- 0.5 * y[t - 1] + 0.4 * x[t] + rnorm(1, sd = 0.3)
    data.frame(id = i, t = 1:60, d_y = c(NA, diff(y)), d_x = c(NA, diff(x)),
               L_y = c(NA, y[-60]), L_x = c(NA, x[-60]))
  }))
}
fit <- function(d, ...) {
  xtpqardl(d_y ~ d_x, d, id = "id", time = "t", lr = c("L_y", "L_x"), tau = 0.5,
           model = "mg", ...)
}

test_that("missing values inside a panel are reported, the first row is not", {
  d <- make()
  expect_no_warning(a <- fit(d))
  e <- d
  e$d_x[30] <- NA
  expect_warning(b <- fit(e), "1 row\\(s\\) after")
  expect_equal(b$n_dropped, a$n_dropped + 1)
})

test_that("digits sets the decimals of the summary tables", {
  s <- summary(fit(make()))
  a <- capture.output(print(s))
  b <- capture.output(print(s, digits = 2))
  expect_identical(a, capture.output(print(s, digits = 4)))
  expect_true(any(grepl(sprintf("%.4f", s$lr_table$estimate[1]), a, fixed = TRUE)))
  expect_false(any(grepl(sprintf("%.4f", s$lr_table$estimate[1]), b, fixed = TRUE)))
  expect_true(any(grepl(sprintf("%.2f", s$lr_table$estimate[1]), b, fixed = TRUE)))
  expect_error(print(s, digits = -1), "digits")
})
