# Rscript verification/spatial/pairs.R
# Compare the initial a95f96c and revised panels separately. Both checks
# require every subset and sign count to agree. Allow 2e-10 absolute and
# 2e-11 relative on means, regression SEs and Satterthwaite limits for
# rounding in reductions over up to 55000 features.
source("verification/core/compare.R")
source("40_spatial/center_and_flanks.R")
base <- "40_spatial/tables"
ref <- "../investigations/spatial/results"
retained <- file.path(Sys.getenv("BAP1_RETAINED", "/data2/codex/work/retained"), "spatial")
first <- read_tsv(file.path(base, "first_pass.tsv"))
checks <- list(compare_tables(first, file.path(ref,"first_pass.tsv"), "first_pass",
            c("assay","window","group","mark"), names(first)[8:ncol(first)], 2e-10, 2e-11),
   compare_tables(file.path(base,"paired_support.tsv"), file.path(ref,"paired_support.tsv"),
                  "support", c("assay","group")))
for (version in c("original","revised")) {
  path <- if (version == "original") "40_spatial/historical" else base
  source_dir <- if (version == "original") "verification/spatial/a95f96c" else ref
  for (name in c("estimates","libraries","sample_pairs","signs")) {
    file <- paste0("paired_", name, ".tsv")
    old <- file.path(source_dir, paste0(file, if (version == "original") ".gz" else ""))
    keys <- c("assay", "group", "subset", "mark", if (name != "signs") "region",
              if (name == "estimates") "effect", if (name == "libraries") "sample_id")
    decimal <- switch(name, estimates = c(groups, "delta","se","df","lo","hi"), libraries = "value",
                      sample_pairs = c("batch1","batch2","minimum_pair","maximum_pair"), signs = character())
    checks[[paste(version,name)]] <- compare_tables(file.path(path,file),old,paste(version,name),
                                                   keys,decimal,2e-10,2e-11)
  }
}
save_comparison(do.call(rbind,checks), "verification/spatial/pairs.tsv")
