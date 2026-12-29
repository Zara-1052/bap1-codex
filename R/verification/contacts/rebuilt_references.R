# Alternative reference paths used in contact checks after the original
# scratch copies were retired. Run regenerate_32_reference.py before
# regenerate_35_reference.py. Chapters 37 and 38 use their own scripts.
# A missing reference is always an error. No R result serves as its own
# historical comparison target.
reference_directory <- function(stage) {
  spec <- switch(as.character(stage),
    "32"=c("BAP1_DIAGONAL_REFERENCE","diagonal_reference"),
    "35"=c("BAP1_PARTNER_REFERENCE","partner_reference_25kb"),
    "37"=c("BAP1_NETWORK_REFERENCE","network_reference"),
    "38"=c("BAP1_GENIC_REFERENCE","genic_reference"),
    stop("Unexpected chapter ",stage))
  scratch <- Sys.getenv("TMPDIR")
  folder <- Sys.getenv(spec[1],if (nzchar(scratch)) file.path(scratch,spec[2]) else "")
  if (!nzchar(folder) || !dir.exists(folder)) {
    stop("Run verification/contacts/regenerate_",stage,
       "_reference.py in the same private TMPDIR first, or supply ",spec[1])
  }
  cat("Independent reference for",stage,"in",folder,"\n")
  dir.create("verification/contacts/rebuilt",showWarnings=FALSE)
  normalizePath(folder,mustWork=TRUE)
}
