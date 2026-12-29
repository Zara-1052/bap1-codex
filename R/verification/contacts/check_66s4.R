# Rscript verification/contacts/check_66s4.R
# Exact class, coordinate and overlap labels plus 1e-11 absolute for
# stored 15-digit R-squared and independent QR beta reductions.
source("verification/contacts/compare.R")
out <- "66_noncg/tables/legacy62"
official <- file.path(Sys.getenv("REPOS","/data2/codex/repos"),
        "mariner_hi-c/biomodal/downstream/plots/visualizations/tables")
earlier <- fread(file.path(official,"62_chromatin_state_r2.tsv"))
states <- fread(file.path(out,"states.tsv"))
members <- fread(file.path(out,"state_labels.tsv.gz"))
q4 <- fread("66_noncg/tables/legacy56/chromatin_context.tsv.gz")
key <- c("Chr","Start","End")
x <- members[q4, on = key]
stopifnot(!anyDuplicated(members,by = key), all(x$chromatin_state == x$i.chromatin_state))
changes <- members[chromatin_state != chromatin_state_bed]
write_precise(changes,"verification/contacts/66s4_bed.tsv")
write_comparisons(list(
   check_columns(states[coordinates == "laboratory"],earlier,"state model","chromatin_state",tolerance = 1e-11,exact = "n"),
   check_columns(x,q4,"earlier GST gains",key,fields = intersect(names(q4),names(members)))
),"66s4.tsv")
