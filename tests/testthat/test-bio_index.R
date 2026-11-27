# ==============================================================================
# Internal trait block selection
# ==============================================================================

test_that(".select_blocks handles a single trait block", {

  df <- data.frame(
    a = 1:3,
    b = 4:6,
    c = 7:9
  )

  res <- .select_blocks(df, 3)

  expect_length(res, 1)
  expect_equal(res[[1]], df)
})


test_that(".select_blocks handles unequal trait block sizes", {

  df <- as.data.frame(
    matrix(1:18, nrow = 3, ncol = 6)
  )

  res <- .select_blocks(df, c(2, 3, 1))

  expect_length(res, 3)

  expect_equal(res[[1]], df[, 1:2, drop = FALSE])
  expect_equal(res[[2]], df[, 3:5, drop = FALSE])
  expect_equal(res[[3]], df[, 6, drop = FALSE])
})

# ==============================================================================
# Internal trait block selection
# ==============================================================================

test_that(".select_blocks handles a single trait block", {

  df <- data.frame(
    a = 1:3,
    b = 4:6,
    c = 7:9
  )

  res <- .select_blocks(df, 3)

  expect_length(res, 1)
  expect_equal(res[[1]], df)
})


test_that(".select_blocks handles unequal trait block sizes", {

  df <- as.data.frame(
    matrix(1:18, nrow = 3, ncol = 6)
  )

  res <- .select_blocks(df, c(2, 3, 1))

  expect_length(res, 3)

  expect_equal(res[[1]], df[, 1:2, drop = FALSE])
  expect_equal(res[[2]], df[, 3:5, drop = FALSE])
  expect_equal(res[[3]], df[, 6, drop = FALSE])
})
