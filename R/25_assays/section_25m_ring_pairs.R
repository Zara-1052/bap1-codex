# 25_assays/section_25m_ring_pairs.R
# How large are class shifts when similarly labelled RING1B libraries are compared?
# Unit: one directional comparison B relative to A in a single preparation.
# Inputs: 25g library fractions and territories. Recreate the rounded
# display values and the Hox territory estimated from that display.
# Outputs: tables/ring/ retained label comparisons, all nine same-date
# genotype comparisons, control spread and correlations with quiet.
# Working directory: research/R
# Rscript 25_assays/section_25m_ring_pairs.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("25_assays/excess_share.R")
root <- assay_root
out <- file.path(root,"ring")
data <- readRDS(file.path(root,"excess/shares_and_territory.rds"))
d <- data$x[assay=="RING1B_adult"]
hox <- fread(file.path(root,"excess/hox_library_shares.tsv"))[assay=="RING1B_adult"]
groups <- c("quiet","active","bivalent","me3_only","ov_up","ov_down","ov_invariant","ub_other","hox")
marked <- c("260810_p3","260430_p4")
control <- d[primary==TRUE & genotype=="ctrl",sample]
mutant <- d[primary==TRUE & genotype=="mut",sample]

# 25m.1  Register both the original four pairs and every cross-pair ----
# Keep the historical deletion labels only to understand the earlier
# stratification. Failure to detect a deletion did not establish a
# control genotype. The current estimate retains all three mutants.
pairs <- merge(d[genotype=="ctrl",.(unit=pair,A=sample)],
               d[genotype=="mut",.(unit=pair,B=sample)],by="unit")
pairs[,c("kind","deleted"):=list("labelled_pair",unit %in% marked)]
null <- as.data.table(t(combn(control,2)))
setnames(null,c("A","B"))
null[,kind:="null_ctrl_ctrl"]
within_mutants <- data.table(A=c(mutant[1],mutant[1],mutant[2]),B=c(mutant[2],mutant[3],mutant[3]),
      kind=c("null_mut_mut_undeleted","deleted_vs_undeleted_mut","deleted_vs_undeleted_mut"))
unpaired <- rbind(null,within_mutants,use.names=TRUE)
unpaired[,unit:=paste0(A,"->",B)]
historical <- rbindlist(list(pairs,unpaired),use.names=TRUE,fill=TRUE)
all_pairs <- CJ(A=control,B=mutant)
all_pairs[,kind:=ifelse(sub(".*ctrl","",A)==sub(".*mut","",B),"labelled","cross")]
all_pairs <- rbind(all_pairs,null[,.(A,B,kind="ctrl-ctrl")],
                   pairs[unit=="260430_p4",.(A,B,kind="labelled_p4")],use.names=TRUE)
stopifnot(!anyDuplicated(all_pairs,by=c("A","B")))

# 25m.2  Recreate the ratio from the six-significant-digit inputs ----
# The historical review inferred Hox territory by dividing a printed
# share by printed enrichment. Keep the direct 25a area for the current
# analysis and the median implied area for the historical comparison.
implied <- reported(hox$s_hox,6)/reported(hox$e_hox,6)
stopifnot(diff(range(implied))/median(implied)<1e-4)
print(c(measured=data$t["hox"],implied=median(implied)))
powers <- list()
for (release in c("current","reported")) {
  area <- data$t[groups]
  input <- copy(d)
  if(release=="reported") {
    input <- displayed(input,groups,6)
    area[] <- reported(area,6)
    area["hox"] <- median(implied)
  }
  combinations <- unique(rbind(historical[,.(A,B)],all_pairs[,.(A,B)]))
  tests <- rbindlist(lapply(seq_len(nrow(combinations)),function(i) {
    baseline <- combinations$A[i]
    test <- combinations$B[i]
    x <- mean_profile(input[sample==baseline],groups)
    y <- mean_profile(input[sample==test],groups)
    effect <- compare_fractions(x,y,area)
    cbind(A=baseline,B=test,effect)
  }))
  powers[[release]] <- dcast(tests,A+B~quantity,value.var=c("raw","R","adj"))
}
values <- rbindlist(powers,idcol="release")
labelled <- merge(historical,values,by=c("A","B"))
cross <- merge(all_pairs,values,by=c("A","B"))
print(cross[release=="current" & kind %in% c("labelled","cross"),
      .(adjusted_up=mean(adj_ov_up),adjusted_down=mean(adj_ov_down),adjusted_hox=mean(adj_hox)),by=B])
write_precise(labelled,file.path(out,"labelled_pairs.tsv"))
write_precise(cross,file.path(out,"cross_pairs.tsv"))

# 25m.3  Is the largest Hox loss also the weakest library? ----
# The same control pairs contribute to multiple comparisons. Treat the
# ranges and the correlations across only four pairs as descriptive.
show <- c("R_quiet","raw_me3_only","raw_ov_up","raw_ov_down","raw_hox",
          "adj_me3_only","adj_active","adj_bivalent","adj_ov_up","adj_ov_down","adj_hox")
tall <- melt(labelled,id.vars=c("release","kind","unit","deleted"),measure.vars=show,variable.name="quantity")
summary <- tall[,{
  all <- value[kind=="labelled_pair"]
  ctrl <- abs(value[kind=="null_ctrl_ctrl"])
  list(primary=mean(value[startsWith(unit,"260810")]),all4=mean(all),
       deleted_p3_p4=mean(value[deleted %in% TRUE]),undeleted_p1_p2=mean(value[deleted %in% FALSE]),
       null_ctrl_ctrl_mean_abs=mean(ctrl),null_ctrl_ctrl_max_abs=max(ctrl),
       mut3_vs_mut1_mut2_mean=mean(value[kind=="deleted_vs_undeleted_mut"]))
},by=.(release,quantity)]
correlations <- labelled[kind=="labelled_pair",
        lapply(.SD,function(x)cor(x,R_quiet)),by=release,
        .SDcols=c("raw_hox","adj_hox","raw_me3_only","adj_ov_up","adj_ov_down")]
print(correlations)
write_precise(summary,file.path(out,"pair_summary.tsv"))
write_precise(correlations,file.path(out,"quiet_correlations.tsv"))
cat("Saved all matched and same-label contrasts in",out,"\n")
