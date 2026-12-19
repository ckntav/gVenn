# Toy case with known widths:
# A = chr1:1-1000, B = chr1:901-1100
# disjoin -> A only 1-900 (900 bp), A&B 901-1000 (100 bp), B only 1001-1100 (100 bp)
make_toy_coverage <- function(mode = "disjoin") {
    A <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 1000))
    B <- GenomicRanges::GRanges("chr1", IRanges::IRanges(901, 1100))
    computeOverlaps(list(A = A, B = B), mode = mode)
}

test_that("coverageByCombination() sums disjoint widths per combination", {
    skip_if_not_installed("GenomicRanges")
    res <- make_toy_coverage()

    bp <- coverageByCombination(res, style = "eulerr")
    expect_equal(bp[c("A", "A&B", "B")], c(A = 900, `A&B` = 100, B = 100))

    codes <- coverageByCombination(res, style = "code")
    expect_equal(codes[c("10", "11", "01")], c(`10` = 900, `11` = 100, `01` = 100))

    # Codes follow the requested set order
    codes_rev <- coverageByCombination(res, set_order = c("B", "A"), style = "code")
    expect_equal(codes_rev[c("01", "11", "10")], c(`01` = 900, `11` = 100, `10` = 100))

    # Coverage partitions the union exactly
    expect_equal(sum(bp), 1100)
})

test_that("coverageBySet() returns each set's own footprint", {
    skip_if_not_installed("GenomicRanges")
    expect_equal(coverageBySet(make_toy_coverage()), c(A = 1000, B = 200))
})

test_that("coverageUnit() switches between bp, kb and Mb", {
    expect_equal(coverageUnit(999)$label, "bp")
    expect_equal(coverageUnit(1000)$label, "kb")
    expect_equal(coverageUnit(999999)$label, "kb")
    expect_equal(coverageUnit(1e6)$label, "Mb")
    expect_equal(coverageUnit(c(10, 2e6))$divisor, 1e6)
})

test_that("checkCoverageInput() refuses reduce mode and set overlaps", {
    skip_if_not_installed("GenomicRanges")
    expect_error(checkCoverageInput(make_toy_coverage("reduce")), "disjoin")
    expect_error(
        checkCoverageInput(computeOverlaps(list(a = c("x", "y"), b = "y"))),
        "only defined for genomic regions"
    )
    expect_true(checkCoverageInput(make_toy_coverage()))
})

test_that("plotVenn(quantity = 'coverage') fits base pairs with units", {
    skip_if_not_installed("GenomicRanges")
    skip_if_not_installed("eulerr")
    res <- make_toy_coverage()

    v <- suppressMessages(plotVenn(res, quantity = "coverage"))
    fit <- attr(v, "euler_fit")
    expect_equal(fit$original.values[c("A", "B", "A&B")],
                 c(A = 900, B = 100, `A&B` = 100))

    labels <- unlist(lapply(v$children, function(ch) {
        out <- character(0)
        walk <- function(g) {
            if (inherits(g, "text")) out <<- c(out, g$label)
            if (!is.null(g$children)) for (k in g$children) walk(k)
        }
        walk(ch)
        out
    }))
    expect_true("900 bp" %in% labels)

    # Region counts stay the default
    v_regions <- suppressMessages(plotVenn(res))
    expect_equal(sum(attr(v_regions, "euler_fit")$original.values),
                 nrow(res$overlap_matrix))
})

test_that("plotVenn(quantity = 'coverage') errors in reduce mode and for sets", {
    skip_if_not_installed("GenomicRanges")
    expect_error(plotVenn(make_toy_coverage("reduce"), quantity = "coverage"),
                 "disjoin")
    expect_error(plotVenn(computeOverlaps(list(a = c("x", "y"), b = "y")),
                          quantity = "coverage"),
                 "only defined for genomic regions")
})

test_that("plotUpSet(quantity = 'coverage') plots base pairs", {
    skip_on_cran()
    skip_if_not_installed("ComplexHeatmap")
    skip_if_not_installed("GenomicRanges")
    res <- make_toy_coverage()

    # Set A covers 1000 bp, so both annotations share the kb unit
    u <- plotUpSet(res, quantity = "coverage")
    expect_true(inherits(u, "Heatmap") || inherits(u, "HeatmapList"))
    expect_true("Coverage (kb)" %in% names(u@right_annotation@anno_list))
    expect_true("Intersection\ncoverage (kb)" %in% names(u@top_annotation@anno_list))

    expect_error(plotUpSet(make_toy_coverage("reduce"), quantity = "coverage"),
                 "disjoin")
    expect_error(plotUpSet(computeOverlaps(list(a = c("x", "y"), b = "y")),
                           quantity = "coverage"),
                 "only defined for genomic regions")
})
