# Rscript verification/contacts/check_66i2.R
# Same estimator, complete prediction vectors at single precision. Exact
# stored outputs, discrete outcomes and chromosome identities. 1e-10 for
# unrounded performance statistics with independent summation.
source("verification/contacts/compare.R")
source("66_noncg/feature_tables.R")
methods <- strsplit(Sys.getenv("NONCG_METHODS","emseq,wgbs"),",",fixed=TRUE)[[1]]
tag <- Sys.getenv("NONCG_CHECK_SUFFIX","")
tests <- list()
for (method in methods) {
    stem <- paste(method,"tile",sep = "_")
    name <- paste0("trees_",stem,".parquet")
    x <- read_parquet(file.path("66_noncg/predictions",name))
    y <- read_parquet(file.path("/data2/codex/work/retained/noncg/predictions",name))
    tests[[name]] <- check_columns(x,y,stem)
    for (field in c("model","gain")) {
        file <- paste0("trees_",field,"_",stem,".tsv")
        u <- fread(file.path("66_noncg/tables",file))
        v <- fread(file.path("../investigations/noncg/results",file))
        keys <- c("feature","method","outcome","kind","population","within_bp",
                 if (field == "model") "model" else c("smaller","larger"))
        tests[[file]] <- check_columns(u,v,file,keys,tolerance = 1e-10,exact = c("n","n_chr_win"))
    }
}
write_comparisons(tests,paste0("66i2",tag,".tsv"))
