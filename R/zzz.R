#' Today's Date at Package Load Time
#'
#' This variable stores the current date (in "yyyymmdd" format) at the time the
#' package is loaded. It is useful for reproducible filenames (e.g., in
#' `saveViz()`), and is automatically set when the package is attached.
#'
#' @format A character string (e.g., "20250624").
#' @export
#'
#' @examples
#' # Print the date stored at package load
#' library(gVenn)
#' today
#'
#' # Use it in a filename
#' paste0("venn_plot_", today, ".pdf")
today <- NULL

get_today <- function() {
    gsub("-", "", as.character(lubridate::today()))
}

.onLoad <- function(libname, pkgname) {
    # Assign to the namespace (for internal access)
    ns <- asNamespace(pkgname)
    assign("today", get_today(), envir = ns)

    # Assign to the package environment (for user access)
    assign("today", get_today(), envir = parent.env(environment()))
}

# Build the message shown when the package is attached
startup_message <- function(pkgname = "gVenn") {
    # Box-drawing line, or plain dashes where UTF-8 is not available
    line <- if (isTRUE(l10n_info()[["UTF-8"]])) "\u2500" else "-"
    title <- paste0(
        strrep(line, 2), " ", pkgname, " ", getNamespaceVersion(pkgname), " "
    )
    header <- paste0(title, strrep(line, max(0, 72 - nchar(title))))
    paste(
        header,
        "Tutorials: https://ckntav.github.io/gVenn_manuscript/",
        "Web application: https://www.gvenn.com/",
        "",
        "If you use it in published research, please cite:",
        "Tav C, Droit A. gVenn: an R package for proportional Venn diagrams of",
        "  genomic regions and gene set overlaps. NAR Genomics and",
        "  Bioinformatics 2026. https://doi.org/10.1093/nargab/lqag152",
        "",
        "This message can be suppressed by:",
        "  suppressPackageStartupMessages(library(gVenn))",
        strrep(line, 72),
        sep = "\n"
    )
}

.onAttach <- function(libname, pkgname) {
    packageStartupMessage(startup_message(pkgname))
}
