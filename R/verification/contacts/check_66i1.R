# Rscript verification/contacts/check_66i1.R
# Exact sample keys, chromosome decisions, rank and coverage memberships.
# Published model summaries allow 1e-10 absolute for standardized OLS and
# 5e-9 relative for nine significant digits. Archived predictions were
# float32. Record the full bitwise comparison and independently verify
# absolute differences to <= 1e-7 times max(1,abs(prediction)).
source("verification/contacts/compare.R")
source("66_noncg/feature_tables.R")
panels <- strsplit(Sys.getenv("NONCG_FEATURES","tile,GST401,GSTbroad,K119ub,gene"),",",fixed=TRUE)[[1L]]
tag <- Sys.getenv("NONCG_CHECK_SUFFIX","")
folder <- "66_noncg/tables"
pred <- "66_noncg/predictions"
old <- "../investigations/noncg/results"
prior <- "/data2/codex/work/retained/noncg/predictions"
base <- c("feature","outcome","method","kind","population","within_bp")
checks <- list()
for (mark in panels) {
    for (type in c("model","gain")) {
        file <- paste0("heldout_",type,"_",mark,".tsv")
        x <- fread(file.path(folder,file))
        y <- fread(file.path(old,file))
        key <- c(base, if (type == "model") "model" else c("smaller","larger"))
        checks[[file]] <- check_columns(x,y,file,key,tolerance = 1e-10,relative = 5e-9,exact = c("n","n_chr_win"))
        if (type == "gain") {
            audit <- merge(x,y,by = key)
            for (v in c("R2_gain","jack_low","jack_high")) {
                a <- audit[[paste0(v,".x")]]
                b <- audit[[paste0(v,".y")]]
                stopifnot(all(sign(a) == sign(b)))
            }
        }
    }
    details <- readRDS(file.path(pred,paste0(mark,"_training.rds")))
    for (entry in details$fits) {
        selected <- details$keys[entry$rows]
        stopifnot(all(selected$fold5 == (as.integer(sub("chr","",selected$chr)) - 1L) %% 5L),
                  sum(entry$chromosome_size) == nrow(selected))
        for (i in seq_along(entry$fits)) {
            held <- entry$fits[[i]]$test_chromosomes
            stopifnot(all((held - 1L) %% 5L == i - 1L))
        }
    }
    for (method in c("emseq","wgbs")) for (type in c("primary","coverage")) {
        file <- paste0(mark,"_",method,"_",type,".parquet")
        x <- read_parquet(file.path(pred,file))
        y <- read_parquet(file.path(prior,file))
        stopifnot(setequal(names(x),names(y)))
        for (column in setdiff(names(x),c("chr","row","start","end","target","fold5"))) {
            stopifnot(all(abs(x[[column]] - y[[column]]) <= 1e-7 * pmax(1, abs(y[[column]]))))
        }
        checks[[file]] <- check_columns(x,y,file,tolerance = 1e-7,relative = 1e-7,
                           exact = c("chr","row","start","end","target","fold5"))
    }
}
write_comparisons(checks, paste0("66i1",tag,".tsv"))
