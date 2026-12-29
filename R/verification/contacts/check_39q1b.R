# Rscript verification/contacts/check_39q1b.R
# All 28 original output lines across the four maps, not the later
# normalized runs. Counts and the trans prior are exact. Quantile
# interpolation permits 1e-12 absolute for floating expression order.
source("verification/contacts/compare.R")
old <- "../reviews/opus_audit/hic_outside_note/results"
excerpt <- readLines(file.path(old,"evidence_fithic_code_excerpt.txt"))
method <- readLines("/home/ubuntu/miniconda3/envs/cooltools/lib/python3.12/site-packages/fithic/fithic.py")
nonempty <- trimws(excerpt)
nonempty <- nonempty[nzchar(nonempty) & !startsWith(nonempty,"#")]
stopifnot(all(nonempty %in% trimws(method)))
lines <- readLines(file.path(old,"evidence_fithic_log_excerpt.txt"))
index <- grep("^== ",lines)
stopifnot(length(index)==4L)
reference <- list()
for (i in index) {
    age <- if (grepl("_P13",lines[i])) "P13" else "adult"
    geno <- if (grepl("/ctrl_",lines[i])) "ctrl" else "mut"
    numbers <- function(j) {
        line <- lines[i+j]
        as.numeric(regmatches(line,gregexpr("[0-9]+(?:[.][0-9]*)?(?:e-[0-9]+)?",line,perl=TRUE))[[1]])
    }
    reference[[length(reference)+1L]] <- data.table(id=paste(age,geno,sep="_"),
       observed_pairs=numbers(1)[1],contacts=numbers(1)[2],possible_pairs=numbers(2)[1],
       prior=numbers(3)[1],p05=numbers(4)[2],median=numbers(5)[2],p95=numbers(6)[2],
       bins=numbers(7)[1],discarded=numbers(7)[2])
}
observed <- fread("39_trans/tables/initial_bias_summary.tsv")
checks <- list(check_columns(observed,rbindlist(reference),"historical bias and trans log","id",
      tolerance=1e-12,exact=c("observed_pairs","contacts","possible_pairs","bins","discarded","prior")))
write_comparisons(checks,"39q1b.tsv")
