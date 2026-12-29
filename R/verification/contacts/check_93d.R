# Rscript verification/contacts/check_93d.R
# Exact coordinates, eligibility, signs, ties and displayed decimals.
# Use 1e-12 for unrounded means with different floating summation order.
source("verification/contacts/compare.R")
source("shared/formats.R")
path <- "93_rechecks/tables/cortex"
prior <- "../reviews/opus_audit/astra_unreviewed"
replay <- as.data.table(read_parquet("../investigations/nsd_check/results/windows.parquet"))
observed <- fread(file.path(path, "window_decisions.tsv.gz"))
checks <- list()
replay[, `:=`(complete = shared == n & aligned == n, shared_only = shared == n,
   both_paired = ncwt_paired == n & ncko_paired == n, change = (ncko_raw - ncwt_raw) * 100,
   normal_gain = gain11, normal_loss = loss11, gain_KR_only = gain11 & flag_both & !flag_ac_loss,
   gain_Ac_only = gain11 & !flag_both & flag_ac_loss,
   gain_neither = gain11 & flag_neither & !flag_ac_loss,
   gain_both = gain11 & flag_both & flag_ac_loss)]
checks$membership <- check_columns(observed, replay, "all membership choices", c("chrom", "start"),
                                   names(observed), tolerance = 1e-12,
                                   exact = setdiff(names(observed), c("ncwt_raw", "ncko_raw", "change")))
est <- fread(file.path(path, "group_changes.tsv"))[rule == "complete"]
setnames(est, "estimate", "change")
archive <- fread(file.path(prior, "results/nsd_L1.tsv"))
checks$unrounded <- check_columns(est, archive, "all five groups", "group", tolerance = 5e-5,
   exact = c("complete", "nominated", "lower", "equal", "higher"))
for (col in c("control", "cKO", "change", "lo", "hi")) set(est, j = col, value = round(est[[col]], 4))
checks$display <- check_columns(est, archive, "four-decimal release", "group")
differences <- fread(file.path(path, "contrasts.tsv"))
log <- readLines(file.path(prior, "logs/nsd_L1.log"))
for (label in c("KR", "gain")) {
   line <- grep(paste0("^",label," - "),log,value=TRUE)
   estimate <- as.numeric(strsplit(gsub("[,\\[\\]]", "", sub("^.*: ", "", line), perl = TRUE), " ")[[1]])
   key <- if (label == "KR") "gain_KR_only" else "normal_gain"
   value <- as.numeric(differences[first == key & rule == "complete", .(estimate, lo, hi)])
   stopifnot(length(value) == 3, length(estimate) == 3)
   checks[[label]] <- check_columns(data.frame(value = round(value, 2)), data.frame(value = estimate),
                                   paste(label,"difference logged"))
}
recheck <- differences[rule == "shared_only" & first == "gain_KR_only",
      .(check = "nsd_KR_minus_Ac", n_gain = observed[gain11 & shared_only, .N],
        n_KR = n_first, n_Ac = n_second, estimate, lo, hi)]
checks$recheck <- check_columns(recheck, fread(file.path(prior, "verify/results/nsd_check.tsv")),
   "shared-only follow-up", "check", tolerance = 1e-12, exact = c("n_gain", "n_KR", "n_Ac"))
verifier <- readLines(file.path(prior, "verify/logs/v_small_checks.log"))
alt <- as.integer(sub("^.*: ", "", grep("^alt complete rule", verifier, value = TRUE)))
checks$alternative <- check_columns(data.frame(n = observed[gain11 & both_paired, .N]),
                                    data.frame(n = alt), "group-specific pairing alternative")
stopifnot(nrow(fread(file.path(path, "coverage_changes.tsv"))) == 0L)
print(observed[, .(n = .N, overlap = sum(gain_both), complete_overlap = sum(gain_both & complete)),
               by = gain11])
write_comparisons(checks, "93d.tsv")
