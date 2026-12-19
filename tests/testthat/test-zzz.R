test_that("get_today returns YYYYMMDD string", {
    val <- get_today()
    expect_type(val, "character")
    expect_equal(nchar(val), 8L)
    expect_match(val, "^[0-9]{8}$")
})

test_that("exported `today` looks like YYYYMMDD at runtime", {
    pkgname <- "gVenn"
    exported <- getExportedValue(pkgname, "today")

    expect_type(exported, "character")
    expect_equal(length(exported), 1L)
    expect_equal(nchar(exported), 8L)
    expect_match(exported, "^[0-9]{8}$")
})

test_that("startup message shows the installed version and the citation", {
    msg <- startup_message()
    expect_type(msg, "character")
    expect_length(msg, 1L)
    version <- as.character(utils::packageVersion("gVenn"))
    expect_match(msg, paste("gVenn", version), fixed = TRUE)
    expect_match(msg, "10.1093/nargab/lqag152", fixed = TRUE)
})

test_that("attaching emits a suppressible startup message", {
    expect_message(
        .onAttach(NULL, "gVenn"),
        "please cite",
        class = "packageStartupMessage"
    )
    expect_silent(suppressPackageStartupMessages(.onAttach(NULL, "gVenn")))
})
