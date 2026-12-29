# Rscript verification/external/check_54r.R
# Recheck discrete fragment decisions and all resampled numerator and
# denominator pairs exactly. The published QC percentages use 9 digits.
source("verification/core/compare.R")
root <- "54_tissue/review"
old <- "../reviews/gu_critique"
replay <- "verification/external/54r_replay"
by_site <- c("run","pos0","reverse")
by_draw <- c("run","subset","name","batch","draw")
ev <- list()
earlier <- read_tsv(file.path(root,"quarter_sites.tsv.gz"))
quarter <- subset(read_tsv("54_tissue/tables/gu_positive_quarter.tsv.gz"),material=="neurons")
ev$early <- compare_tables(earlier,quarter[names(earlier)],"early",by_site,"TM",1e-12)
ev$later <- compare_tables(file.path(root,"heldout.tsv.gz"),file.path(old,"heldout.tsv.gz"),
                           "later",by_site,"TM",1e-12)
ev$qc <- compare_tables(file.path(root,"heldout_qc.tsv"),file.path(old,"heldout_qc.tsv"),"qc",
                        c("run","subset","name"),c("pct","lo","hi"),1e-12,5.1e-9)
fragments <- read_tsv(file.path(root,"fragment_counts.tsv.gz"))
existing <- read_tsv(file.path(replay,"fragments.tsv.gz"))
existing$eligible <- existing$calls>=10
existing$mixed <- existing$eligible & existing$kept>0 & existing$kept<existing$calls
ev$fragments <- compare_tables(fragments,existing,"fragments",c("run","subset","name","spot"))
ev$bootstrap <- compare_tables(file.path(root,"fragment_resamples.tsv.gz"),file.path(replay,"draws.tsv.gz"),
                               "draws",by_draw,"pct",1e-13)
save_comparison(do.call(rbind,ev),"verification/external/54r.tsv")
