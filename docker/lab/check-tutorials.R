# Render the tutorials shipped in the lab image (~/notebooks), to check that
# the image can run them. Used by `make check-lab` in docker/Makefile, which
# mounts this file into a throwaway lab container; it is not part of the image.
#
# Usage: Rscript check-tutorials.R [tutorial.Rmd ...]
#   No arguments: render every .Rmd/.rmd in ~/notebooks.
# Exit status 1 if any tutorial fails or is missing.

args <- commandArgs(trailingOnly = TRUE)
setwd(file.path(Sys.getenv("HOME"), "notebooks"))

files <- if (length(args) > 0) args else list.files(".", pattern = "[Rr]md$")
if (length(files) == 0) {
    cat("No R Markdown files found in", getwd(), "\n")
    quit(status = 1)
}

status <- character(0)
for (f in files) {
    cat("\n===== Rendering:", f, "\n")
    if (!file.exists(f)) {
        status[f] <- "MISSING"
    } else {
        # Same parameters as `make render-tutorials` in training/Makefile
        r <- try(rmarkdown::render(f, output_format = "md_document",
                                   params = list(eval_optional = FALSE,
                                                 cache = FALSE),
                                   envir = new.env()))
        status[f] <- if (inherits(r, "try-error")) "FAILED" else "OK"
    }
    cat("===== RESULT:", f, status[f], "\n")
}

cat("\n===== SUMMARY\n")
for (f in names(status)) cat(sprintf("  %-7s %s\n", status[f], f))
quit(status = if (all(status == "OK")) 0 else 1)
