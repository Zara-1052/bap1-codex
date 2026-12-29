# Rscript verification/contacts/check_30k.R
# Compare all original and omitted width fields. Keep 30i's 1e-10
# tolerance for aggregate odds and averages. Require all calls,
# coordinate choices, exceptional draws and written digests to be exact.
source("verification/contacts/compare.R")
audit <- "../reviews/audit_contacts"
where <- "verification/contacts"
folder <- "30_loops/historical"
input <- "30_loops/tables"
prior <- file.path(audit, "loops")
key <- c("rule","category","direction")
counts <- c("hits","n","comparison_n","comparison_hits","matched_hits","matched_n","n_zero")
classes <- fread(file.path(folder, "matched_classes.tsv"))
old <- fread(file.path(where, "30k_initial.tsv"))
released <- fread(file.path(prior, "classes.tsv"))
x <- fread(file.path(folder,"zero_class_draws.tsv"))
y <- fread(file.path(where,"30k_initial_zero.tsv"))
tests <- list(
    check_columns(classes, old, "initial matched classes", key, tolerance=1e-10, exact=counts),
    check_columns(classes, released, "final reported classes", key, tolerance=1e-10, exact=counts),
    check_columns(x, y, "undefined log ratio", c(key,"draw"), tolerance=1e-10)
)
logs <- function(name) readLines(file.path(audit,paste0(name,".log")))
first <- logs("selection_first")
stopifnot(any(grepl("divide by zero encountered in log2",first)),
          any(grepl("Columns (6) have mixed types",first,fixed=TRUE)),
          nrow(x)==1L, tail(first,1L)=="PASS")
digests <- fread(file.path(audit,"selection_first.sha256"), header=FALSE,
                 col.names=c("recorded","file"))
digests[, found:=vapply(file.path(audit,file),function(p) digest::digest(file=p,algo="sha256"),"")]
stopifnot(nrow(digests)==5L,all(digests$recorded==digests$found))
fwrite(digests,file.path(where,"30k_retained.tsv"),sep="\t")

# The initial join failed before its first output and before testing P13.
# Compare the erroneous sequence of values with the corresponding
# sequence from the surviving final candidate file. Keep the error
# masks exact. Two near-null VC P values are reported separately in 30a.
winner <- fread(file.path(folder,"winner_order.tsv.gz"))
v <- fread(file.path(prior,"adult_candidates.tsv.gz"))
v[,best:=min(old_q),by=cluster]
chosen <- v[historical==TRUE]
actual <- data.table(row=seq_len(nrow(chosen)),input_component=chosen$cluster,
    sorted_component=sort(chosen$cluster),same_value=chosen$best==chosen[order(cluster)]$old_q)
tests[["order"]] <- check_columns(winner,actual,"first positional comparison","row")
stopifnot(any(grepl("best[v.historical]",logs("candidates_order"),fixed=TRUE)),
          any(grepl("['finest'] not in index",logs("candidates_field"),fixed=TRUE)),
          sprintf("same coordinate under finest %d of %d",sum(chosen$finest),nrow(chosen)) %in%
              logs("candidates_field"))
print(winner[,.(rows=.N,unequal=sum(!same_value),different_components=sum(input_component!=sorted_component))])

# The trace shows three arrays and a failed uniqueness assertion. The
# unsaved first predicate cannot be recovered from that traceback.
# Read the actual shapes in HDF5 order and test the revised predicate.
h5 <- file.path(Sys.getenv("REPOS","/data2/codex/repos"),"mariner_hi-c/loops/outputs",
                "250402-late_outputs/res_5kb/05_extractedassays.h5")
entries <- as.data.table(rhdf5::h5ls(h5))
entries[, shape:=vapply(strsplit(dim," x "),function(x) paste(rev(x),collapse=", "), "")]
entries[, recognized:=shape=="5, 5, 6, 17983"]
failed <- logs("check_h5_layout")
stopifnot(any(grepl("assert len(inputs)==1",failed,fixed=TRUE)),nrow(entries)==3L,
          all(paste0(entries$name," (",entries$shape,")") %in% sub(" [a-z]+[0-9]+$","",failed)),
          sum(entries$recognized)==1L,entries[recognized==TRUE,name]=="assay001")
fwrite(entries,file.path(where,"30k_HDF5.tsv"),sep="\t")

absent <- fread(file.path(folder,"missing_winners.tsv"))
stopifnot(any(grepl("cluster.isin",logs("match_ranking_eligibility"),fixed=TRUE)))
eligible <- fread(file.path(input,"ranking_eligible.tsv.gz"))
for (stage in c("adult","P13")) {
    row <- grep(paste0("^",stage," complete clusters absent"),logs("match_ranking"),value=TRUE)
    ids <- scan(text=sub(".*\\[(.*)\\]","\\1",row),quiet=TRUE)
    lost <- absent[age==stage & historical==TRUE]
    stopifnot(length(ids)==nrow(lost),setequal(ids,lost$cluster),
              all(lost$first_mask | lost$second_mask),
              !any(eligible[age==stage, cluster] %in% ids))
    # Show the source and matched-resolution alternatives side by side.
    print(lost)
}
write_comparisons(tests,"30k.tsv")
