# 25_assays/section_25l_ring_controls.R
# Do RING1B gains and losses exceed the scatter between matched controls?
# Unit: a 260810 library compared with its own partner, each same-day
# control, or the arithmetic mean of the other controls' shares.
# Inputs: 25a territory and 25g paired profiles, plus 25k control comparisons.
# Outputs: tables/ring/ library contrasts, dated pair sets, leave-one-control
# estimates, and the initial deletion-based grouping kept as history.
# Working directory: research/R
# Rscript 25_assays/section_25l_ring_controls.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("25_assays/excess_share.R")
root <- assay_root
out <- file.path(root,"ring")
dir.create(out,showWarnings=FALSE)
data <- readRDS(file.path(root,"excess/shares_and_territory.rds"))
ring <- data$x[assay=="RING1B_adult"]
t <- data$t
main <- ring[primary==TRUE]
controls <- main[genotype=="ctrl",sample]
stopifnot(all(main$date=="260810"),length(controls)==3L)
groups <- c("quiet","ov_up","ov_down","me3_only","active","bivalent","hoxspan")
tests <- fread(file.path(root,"excess/signal_fraction_pairs.tsv"))[assay=="RING1B_adult"]
same_day <- fread(file.path(root,"reassignment/null_pairs.tsv"),na.strings="NA")

# 25l.1  Check enrichment before scaling ----
# Enrichment measures share divided by expected readable territory. Use
# the exact Hox spans first, followed by a check using bin-snapped spans.
enrichment <- ring[,.(sample,date,e_ub_up=ov_up/t["ov_up"],e_ub_down=ov_down/t["ov_down"],
                      e_hox=hox/t["hox"],e_quiet=quiet/t["quiet"])]
enrichment[,e_ub_up_over_ub_down:=e_ub_up/e_ub_down]
print(enrichment)
write_precise(enrichment,file.path(out,"ring1b_raw_enrichment.tsv"))
# Keep the historical split for comparison only. Read-depth differences
# make a negative deletion call ambiguous. Do not relabel any sample.
row <- dcast(tests,pair+R_quiet~quantity,value.var=c("raw","adj"),sep="::")
fields <- c("R_quiet","raw::quiet","raw::me3_only","raw::hox","raw::ov_up","raw::ov_down",
            "adj::me3_only","adj::hox","adj::ov_up","adj::ov_down","adj::bivalent__down","adj::me3_only__up")
initial <- displayed(row[,c("pair",fields),with=FALSE],fields,6)
initial[,mutant_deleted:=pair %in% c("260810_p3","260430_p4")]
write_precise(initial,file.path(out,"historical_deletion_split.tsv"))

# 25l.2  Compare each library against all same-date controls except itself ----
# Two different operations are tested. First take arithmetic means of
# control shares, then apply the nonlinear ratio. Separately average the
# log effects obtained by comparing the target with each control.
all_tests <- list()
for (id in main$sample) {
  available <- setdiff(controls,id)
  refs <- c(list(pooled_mean_shares=available),setNames(as.list(available),available))
  for (reference in names(refs)) {
    chosen <- refs[[reference]]
    control <- mean_profile(main[sample %in% chosen],groups)
    target <- mean_profile(main[sample==id],groups)
    result <- compare_fractions(control,target,t)
    result[quantity=="hoxspan",quantity:="hox"]
    all_tests[[paste(id,reference)]] <- cbind(library=id,reference=reference,result)
  }
}
all <- rbindlist(all_tests)
direct <- dcast(all[quantity!="quiet"],library+reference+R_quiet~quantity,value.var=c("raw","adj"))
direct[,enrich_ov_up:=main$ov_up[match(library,main$sample)]/t["ov_up"]]
direct[,enrich_ov_down:=main$ov_down[match(library,main$sample)]/t["ov_down"]]
print(direct[reference=="pooled_mean_shares",.(library,R_quiet,adj_hox,adj_ov_up,adj_ov_down)])
write_precise(direct,file.path(out,"pooled_mean_shares.tsv"))
reported_pairs <- same_day[assay=="RING1B_adult" & date=="260810" &
                           grepl("ctrl",B) & grepl("mut",A)]
cols <- c("adj::ov_up","adj::me3_only__up","adj::hox","adj::ov_down","adj::bivalent__down",
          "adj::me3_only","R_quiet","raw::me3_only","raw::quiet")
reported_pairs[,(cols):=lapply(.SD,function(z)as.numeric(sprintf("%.4f",z))),.SDcols=cols]
averages <- reported_pairs[,{
  data <- list()
  for (field in cols) {
    z <- .SD[[field]]
    data[[paste0(field,"|mean")]] <- mean(z)
    data[[paste0(field,"|min")]] <- min(z)
    data[[paste0(field,"|max")]] <- max(z)
  }
  data
},by=A,.SDcols=cols]
write_precise(averages,file.path(out,"mean_of_effects.tsv"))

# 25l.3  Compare the current and mixed-date estimates side by side ----
# The independent verification read bin-snapped Hox shares and expected
# territories at six significant digits. Repeat at full precision too.
metrics <- c(ub_up="ov_up",ub_down="ov_down",hox="hoxspan",domains="me3_only")
pair_effects <- estimates <- list()
for (version in c("primary","reported")) {
  area <- t[c("quiet",metrics)]
  data <- copy(ring)
  if (version=="reported") {
    area[] <- reported(area,6L)
    data <- displayed(data,names(area),6L)
  }
  cells <- data[,{
    control <- mean_profile(.SD[genotype=="ctrl"],names(area))
    mutant <- mean_profile(.SD[genotype=="mut"],names(area))
    comparison <- compare_fractions(control,mutant,area)
    comparison[quantity!="quiet"]
  },by=.(date,pair)]
  cells[,quantity:=names(metrics)[match(quantity,metrics)]]
  numbers <- dcast(cells,pair+date+R_quiet~quantity,value.var=c("adj","raw"))
  numbers[,pair:=sub("^.*_","",pair)]
  pair_effects[[version]] <- numbers
  subsets <- list("260810 p1-p3"=numbers[date=="260810"],"all four pairs"=numbers,
                  "260430 p4"=numbers[date=="260430"])
  estimates[[version]] <- rbindlist(lapply(subsets,function(z)
    z[,lapply(.SD,mean),.SDcols=setdiff(names(z),c("pair","date"))]),idcol="cohort")
}
print(estimates$primary)
write_precise(rbindlist(pair_effects,idcol="version"),file.path(out,"ring1b_by_pair.tsv"))
write_precise(rbindlist(estimates,idcol="version"),file.path(out,"ring1b_sets.tsv"))
cat("Saved all RING1B controls and sensitivity results in",out,"\n")
