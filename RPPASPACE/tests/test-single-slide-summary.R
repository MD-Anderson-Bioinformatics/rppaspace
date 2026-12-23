## Regression test for single-slide summary CSV headers (issue #3).
pkg_root <- NULL
for (candidate in c(".", "..", "RPPASPACE")) {
    if (file.exists(file.path(candidate, "DESCRIPTION")) &&
        dir.exists(file.path(candidate, "R"))) {
        pkg_root <- normalizePath(candidate, winslash = "/", mustWork = TRUE)
        break
    }
}

if (requireNamespace("RPPASPACE", quietly = TRUE)) {
    library(RPPASPACE)
    txt_zip <- system.file("extdata", "txt", "txt.zip", package = "RPPASPACE")
} else {
    if (is.null(pkg_root)) {
        stop("Cannot locate RPPASPACE package root")
    }
    library(methods)
    library(doParallel)
    library(foreach)
    library(iterators)
    library(parallel)
    library(grid)

    r_dir <- file.path(pkg_root, "R")
    r_files <- sort(list.files(r_dir, pattern = "\\.R$", full.names = TRUE))
    first <- file.path(r_dir, c(
        "globals.R",
        "AllGenerics.R",
        "utils.R",
        "registration.R",
        "tracking.R",
        "Directory-class.R",
        "NULL-methods.R",
        "bisection.search.R",
        "readQuantification.R"
    ))
    for (f in c(first, setdiff(r_files, first))) {
        source(f)
    }
    registerPkgFitModels()
    registerPkgNormalizationMethods()
    packageDescription <- function(pkg, fields = NULL, ...) {
        if (identical(pkg, "RPPASPACE") && identical(fields, "Version")) {
            return(as.character(read.dcf(file.path(pkg_root, "DESCRIPTION"), fields = "Version")[1, 1]))
        }
        utils::packageDescription(pkg, fields = fields, ...)
    }
    txt_zip <- file.path(pkg_root, "inst", "extdata", "txt", "txt.zip")
}

stopifnot(nzchar(txt_zip), file.exists(txt_zip))

td <- tempfile("rppaspace_test_")
txtdir <- file.path(td, "txt")
outdir <- file.path(td, "out")
dir.create(txtdir, recursive = TRUE)
dir.create(outdir, recursive = TRUE)
oldwd <- setwd(td)
on.exit({
    graphics.off()
    setwd(oldwd)
    unlink(td, recursive = TRUE)
}, add = TRUE)

warningsFileName <<- file.path(outdir, "warnings.txt")
pdf(file.path(td, "plots.pdf"))
unzip(txt_zip, files = "B-Raf.txt", exdir = txtdir)
foreach::registerDoSEQ()

designparams <- RPPADesignParams(
    center = FALSE,
    seriesToIgnore = list(),
    majorXDivisions = 10L,
    majorYDivisions = 10L
)
fitparams <- RPPAFitParams(
    measure = "Net.Value",
    method = "nls",
    model = "logistic",
    trim = 2,
    ci = FALSE,
    ignoreNegative = FALSE,
    warnLevel = -1
)
normparams <- RPPANormalizationParams(method = "none")

rppaset <- RPPASet(
    path = txtdir,
    designparams = designparams,
    fitparams = fitparams,
    normparams = normparams,
    doprefitqc = TRUE,
    parallelClusterSize = 1L,
    warningsFileName = warningsFileName,
    printTimings = FALSE
)
write.summary(rppaset, path = outdir, graphs = FALSE)

expected_header <- "\"\",\"B-Raf\""
for (fname in c(
    "rppaspace_conc_norm_none.csv",
    "rppaspace_conc_raw.csv",
    "rppaspace_ss_ratio.csv"
)) {
    fpath <- file.path(outdir, fname)
    stopifnot(file.exists(fpath))
    header <- readLines(fpath, n = 1)
    if (!identical(header, expected_header)) {
        stop(sprintf(
            "Unexpected header in %s: got %s, expected %s",
            fname, header, expected_header
        ))
    }
    df <- read.csv(fpath, row.names = 1, check.names = FALSE)
    stopifnot(identical(colnames(df), "B-Raf"), nrow(df) > 1)
}

## Also verify non-none 1-column normalization (house) preserves column name
summary_house <- summary(
    new(
        "RPPASet",
        call = rppaset@call,
        design = rppaset@design,
        rppas = rppaset@rppas,
        spatialparams = rppaset@spatialparams,
        prefitqcs = rppaset@prefitqcs,
        fits = rppaset@fits,
        fitparams = rppaset@fitparams,
        normparams = RPPANormalizationParams(
            method = "house",
            arglist = list(antibodies = "B-Raf")
        ),
        completed = rppaset@completed,
        version = rppaset@version,
        residualsrotation = rppaset@residualsrotation
    ),
    onlynormqcgood = FALSE
)
outdir_house <- file.path(td, "out_house")
dir.create(outdir_house, recursive = TRUE)
write.summary(summary_house, path = outdir_house, prefix = "house")
house_header <- readLines(file.path(outdir_house, "house_conc_norm_house-rowcol.csv"), n = 1)
if (!identical(house_header, expected_header)) {
    stop(sprintf(
        "Unexpected header in house_conc_norm_house-rowcol.csv: got %s, expected %s",
        house_header, expected_header
    ))
}

cat("PASS: single-slide summary CSV headers preserved\n")
