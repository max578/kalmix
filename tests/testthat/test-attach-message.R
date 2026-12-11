test_that("attaching the package says that it is experimental", {
  expect_message(
    .onAttach(NULL, "kalmix"),
    "all exports are experimental",
    class = "packageStartupMessage"
  )
  expect_silent(suppressPackageStartupMessages(.onAttach(NULL, "kalmix")))
})
