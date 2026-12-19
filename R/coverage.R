#' Check That an Overlap Object Supports Base-Pair Coverage
#'
#' Internal helper. Coverage is only well defined for a `GenomicOverlapResult`
#' computed with `mode = "disjoin"`: each disjoint segment is covered by
#' exactly one combination of sets, so summing segment widths per overlap group
#' partitions the base pairs exactly. In `mode = "reduce"`, a merged region
#' assigned to e.g. group `"11"` usually also contains positions covered by
#' only one set, so its width would overstate shared coverage. The result
#' object does not keep the input sets, so exact coverage cannot be recovered
#' from it.
#'
#' @param overlap_object An object returned by \code{\link{computeOverlaps}}.
#'
#' @return `invisible(TRUE)`, or an error.
#'
#' @keywords internal
#' @noRd
checkCoverageInput <- function(overlap_object) {
    if (inherits(overlap_object, "SetOverlapResult")) {
        stop("`quantity = \"coverage\"` is only defined for genomic regions, ",
             "not for a SetOverlapResult.", call. = FALSE)
    }
    if (!inherits(overlap_object, "GenomicOverlapResult")) {
        stop("Input must be a GenomicOverlapResult or SetOverlapResult.",
             call. = FALSE)
    }
    if (!identical(overlap_object[["mode"]], "disjoin")) {
        stop("`quantity = \"coverage\"` requires `mode = \"disjoin\"`; rerun ",
             "`computeOverlaps(..., mode = \"disjoin\")`. In reduce mode, a ",
             "merged region can contain positions covered by a single set, so ",
             "its width would overstate shared coverage.", call. = FALSE)
    }
    invisible(TRUE)
}

#' Base-Pair Coverage per Combination of Sets
#'
#' Internal helper. Sums the widths of the disjoint regions of a
#' `GenomicOverlapResult` for each combination of sets.
#'
#' @param overlap_object A `GenomicOverlapResult` with `mode = "disjoin"`.
#' @param set_order Optional character vector of set names giving the column
#'   order used to build the binary codes (`"code"` style only).
#' @param style `"eulerr"` names the result like `"A&B"`; `"code"` names it
#'   with binary codes like `"110"`, in the order of `set_order`.
#'
#' @return A named numeric vector of base pairs, one entry per populated
#'   combination.
#'
#' @keywords internal
#' @noRd
coverageByCombination <- function(overlap_object,
                                  set_order = NULL,
                                  style = c("eulerr", "code")) {
    style <- match.arg(style)
    checkCoverageInput(overlap_object)

    om <- overlap_object[["overlap_matrix"]]
    if (!is.null(set_order)) om <- om[, set_order, drop = FALSE]
    widths <- as.numeric(GenomicRanges::width(overlap_object[["regions"]]))

    # Every disjoint segment belongs to at least one set; guard anyway.
    keep <- rowSums(om) > 0
    om <- om[keep, , drop = FALSE]
    widths <- widths[keep]

    if (style == "code") {
        key <- defineCategories(om)
    } else {
        key <- apply(om, 1, function(r) paste(colnames(om)[r], collapse = "&"))
    }
    bp <- tapply(widths, key, sum)
    stats::setNames(as.numeric(bp), names(bp))
}

#' Base-Pair Coverage per Set
#'
#' Internal helper. For each set, the number of base pairs it covers, i.e. the
#' summed width of the disjoint regions it is present in (each set's own
#' intervals after merging).
#'
#' @param overlap_object A `GenomicOverlapResult` with `mode = "disjoin"`.
#'
#' @return A named numeric vector of base pairs, one entry per set.
#'
#' @keywords internal
#' @noRd
coverageBySet <- function(overlap_object) {
    checkCoverageInput(overlap_object)
    om <- overlap_object[["overlap_matrix"]]
    widths <- as.numeric(GenomicRanges::width(overlap_object[["regions"]]))
    colSums(om * widths)
}

#' Choose a Display Unit for Base-Pair Values
#'
#' Internal helper returning the divisor and label used to display base pairs:
#' `bp` below 1 kb, `kb` below 1 Mb, `Mb` otherwise, based on the largest value.
#'
#' @param x Numeric vector of base pairs.
#'
#' @return A list with `divisor` and `label`.
#'
#' @keywords internal
#' @noRd
coverageUnit <- function(x) {
    m <- if (length(x) == 0) 0 else max(x, na.rm = TRUE)
    if (m < 1e3) {
        list(divisor = 1, label = "bp")
    } else if (m < 1e6) {
        list(divisor = 1e3, label = "kb")
    } else {
        list(divisor = 1e6, label = "Mb")
    }
}

#' Format Scaled Coverage Values for Display
#'
#' Internal helper: three significant digits, no padding or scientific
#' notation.
#'
#' @param x Numeric vector.
#'
#' @return A character vector.
#'
#' @keywords internal
#' @noRd
formatCoverage <- function(x) {
    vapply(x, function(v) format(signif(v, 3), scientific = FALSE, trim = TRUE),
           character(1))
}
