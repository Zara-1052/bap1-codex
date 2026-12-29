# All revised genotype files and the chosen row in each per-age union.
# The seven significant digits were parsed and written twice, so compare
# the exact labels before that additional decimal conversion. Full p and
# q carry separate bounds of half a unit in their last displayed place.
source("verification/contacts/trans_checks.R")
source("39_trans/significance.R")
network <- fread(file.path(out,"network_calls.tsv.gz"))[policy == "installed"]
unions <- fread(file.path(out,"unions.tsv.gz"))[policy=="installed"]
summaries <- fread(file.path(out,"network_counts.tsv"))[policy=="installed"]
earlier <- fread(file.path(snap,"F7_manifest.csv"))
samples_in_order <- c("adult_ctrl","adult_mut","P13_ctrl","P13_mut")
raw <- fread(file.path(out,"raw_depth.tsv"))
tests <- list()
tests$counts <- check_columns(summaries[,.(tp=age,ctrl,mut,union)],earlier,"released totals","tp",
                                  fields=c("ctrl","mut","union"))
format_labels <- function(x) {
    first <- x[["p-value"]]
    second <- x[["q-value"]]
    x[, `:=`(`p-value` = sprintf("%.6e",first),`q-value`=sprintf("%.6e",second))]
    x
}
output_labels <- function(d) {
    format_labels(d[,.(chr1,fragmentMid1=mid1,chr2,fragmentMid2=mid2,contactCount,
                     `p-value`=p,`q-value`=q,bias1,bias2,ExpCC,
                     ab1=sprintf("('%s', %d)",chr1,mid1%/%100000L),
                     ab2=sprintf("('%s', %d)",chr2,mid2%/%100000L))])
}
bias_test <- failure <- list()
for (name in samples_in_order) {
    lab <- fread(file.path(snap,paste0(name,"_hits.csv.gz")))
    selected <- network[id==name]
    d <- readRDS(file.path(out,"prepared",paste0(name,".rds")))
    results <- d$summary
    b <- d$bins[kept==TRUE]
    grouped <- fread(file.path(out,"matched",paste0(name,"_candidates.tsv.gz")))[called_installed==TRUE]
    tests[[name]] <- check_columns(output_labels(selected),format_labels(copy(lab)),paste(name,"initial order"))
    positive <- lab[["p-value"]]>0
    stopifnot(nrow(grouped)==nrow(lab), identical(grouped$p==0,!positive))
    delta <- abs(grouped$p[positive]/lab[["p-value"]][positive]-1)
    q_difference <- abs(grouped$q_installed[positive]/lab[["q-value"]][positive]-1)
    stopifnot(all(delta <= 5.001e-7),all(q_difference <= 5.001e-7))
    # The archived review checked bias1*bias2/n, whose rounding can
    # differ from the installed (1/n)*(bias1*bias2) by one bit.
    prob <- lab$bias1*lab$bias2/results$inter_pairs
    p <- contact_tail(lab$contactCount,results$inter_sum,prob)
    first <- max(abs(p/lab[["p-value"]]-1))
    stopifnot(identical(p == 0,!positive))
    last <- max(abs(p[positive]/lab[["p-value"]][positive]-1))
    stopifnot(is.finite(last),last<1e-5,max(abs(prob*results$inter_sum-lab$ExpCC))<=5.001e-7)
    bias_test[[name]] <- data.table(age=samples[id==name,age],group=samples[id==name,group],
          trans_before=raw[id==name,inter_sum],thin_frac=results$thin_frac,trans_after_mask=results$inter_sum,
          pixels=results$inter_pairs,bins=nrow(b),discarded=sum(!between(b$matched_bias_written,.5,2)),
          median_bias=median(b$matched_bias_written),n_hits=nrow(grouped),both_underflow=sum(!positive),
          max_p_relative_error=last)
    failure[[name]] <- data.table(id=name,first_check=is.finite(first) && first<1e-5,
                   last_check=last<1e-5,zero_count=sum(!positive),diff_p=max(delta),diff_q=max(q_difference),
                   example=if (any(!positive)) paste(unlist(grouped[which(!positive)[1L],.(chr1,mid1,chr2,mid2)]),collapse="|") else "")
}
checks <- rbindlist(failure)
stopifnot(identical(checks$first_check,c(TRUE,TRUE,FALSE,FALSE)))
write_precise(checks,"verification/contacts/39q3_underflow.tsv")
tests$bias <- check_columns(rbindlist(bias_test),fread(file.path(f7,"checks/F7_bias.tsv")),
              "new version review",c("age","group"),exact=c("trans_before","trans_after_mask","pixels","bins",
                "discarded","n_hits","both_underflow"),tolerance=1e-14)
for (stage in c("adult","P13")) {
    lab <- fread(file.path(snap,paste0(stage,"_F7_union.csv.gz")))
    tests[[stage]] <- check_columns(output_labels(unions[age==stage]),format_labels(copy(lab)),paste(stage,"union order"))
}
write_comparisons(tests,"39q34.tsv")
