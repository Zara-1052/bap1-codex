# Isolate the pre-pruning stages and check every eligibility decision.
# Raw identities, support, mark comparisons, thresholds and ranks exact.
# For public CPM only, 1e-11 absolute covers the equivalent decimal
# conversions from 42c. The chosen site IDs and order must remain exact.
source("verification/contacts/compare.R")
source("shared/measurements.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
out <- "29_contacts/tables"
prior <- "../investigations/polycomb/results"
checks <- list()
flow <- fread(file.path(out,"pif_flow.tsv"))
checks$flow <- check_columns(flow,fread(file.path(prior,"pif_flow.tsv")),"eligibility by scope")
sites <- readRDS(file.path(out,"pif_sites.rds"))
ref <- as.data.table(read_parquet(file.path(work,"retained/polycomb/riegman/sites.parquet")))
stopifnot(identical(names(sites),names(ref)))
exact <- setdiff(names(ref),c("priority","accessibility","pc_c","pc_d","e_pc_c","e_pc_d","ncg_frac"))
checks$sites <- check_columns(sites,ref,"all disjoint partners",tolerance=1e-11,exact=exact)
stopifnot(all((sites$me3_d>1)==(ref$me3_d>1)),all((sites$ac_d< -0.5)==(ref$ac_d< -0.5)))
checks$pc <- check_columns(sites,ref,"PC1",fields=c("pc_c","pc_d","e_pc_c","e_pc_d"),tolerance=1e-14)
# Reconstruct hidden eligibility decisions from isolated source copies.
reticulate::source_python("verification/contacts/replay_29p.py")
original <- original_geometry(normalizePath(".."),work,repos)
coding <- fread(file.path(out,"p7_coding_tss.tsv.gz"))[representative==TRUE]
p7 <- readRDS(file.path(out,"p7_contacts.rds"))
p7 <- p7[bait_chrom %in% paste0("chr",1:19) & bait_chrom!="chr9"]
assigned <- coding[p7,on=.(chrom=bait_chrom,start=bait_start,end=bait_end),nomatch=NULL]
assigned[,bait:=tss%/%5000L]
checks$coding <- check_columns(assigned,original$coding,"coding TSS by published interaction",keys="interaction_ID")
possible <- readRDS(file.path(out,"pif_possible.rds"))
decisions <- readRDS(file.path(out,"pif_all_decisions.rds"))
shifts <- fread(file.path(out,"pif_shifted_pairs.tsv.gz"))
for (kind in c("P7","ub")) {
  initial <- original[[paste0(kind,"_possible")]]
  checks[[kind]] <- check_columns(possible[panel==kind],initial,paste(kind,"all candidate sites"),
      keys=c("interaction_ID","id"),tolerance=1e-11,exact=c("center","distance_tss"))
  checks[[paste(kind,"fixed")]] <- check_columns(decisions[panel==kind],original[[paste0(kind,"_range")]],
                                                  paste(kind,"prioritized and in range"))
  checks[[paste(kind,"controls")]] <- check_columns(shifts[panel==kind],original[[paste0(kind,"_controls")]],
         paste(kind,"shifted eligibility"),keys=c("interaction_ID","control","shift"))
}
stopifnot(sum(is.na(sites$accessibility))==nrow(sites[panel=="ub"]))
for (file in list.files("verification/contacts/29p05_first")) {
  stored <- file.path("verification/contacts/29p05_first",file)
  latest <- file.path(out,file)
  stopifnot(identical(digest::digest(file=stored,algo="sha256"),digest::digest(file=latest,algo="sha256")))
}
write_comparisons(checks,"29p57.tsv")
