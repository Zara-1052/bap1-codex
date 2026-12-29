# 29_timing/section_29h01_timing_cohorts.R
# Which gains can test whether a K36-associated H3K27me3 difference changes with age?
# Unit    one active H2AK119ub gain, carrying adult K36 libraries and P12 and adult outcomes
# Inputs  29b1–3 site and flank measurements, 29j01 calibrated labels, 03b signals and 34b RNA
# Outputs 29_timing/tables/ gain panels, seven memberships, H3K36 input matrices and ordered H3K27me3 tracks
# From research/R in mariner_env run
# Rscript 29_timing/section_29h01_timing_cohorts.R

library(data.table)
setDTthreads(1L)
source("29_timing/age_panels.R")
out <- timing_root
dir.create(out,showWarnings=FALSE,recursive=TRUE)
signals <- as.data.table(read_panel("ub","local"))
rna <- as.data.table(tsv_decimal("34_regional/tables/rna_bin_logcpm.tsv.gz"))

# 29h01.1  Recover the broader population before the H3K27me3 filter ----
# The age comparison can include all 5,037 control-acetylated gains.
# The primary 4,752 have the original flank, CpG and control-me3
# requirements. Use primary-only fields solely in that population.
d <- landmark_set("ub","local","all")[epi_ac & direction=="gain"]
near <- landmark_set("ub","near","all")
near <- near[match(d$landmark,landmark)]
stopifnot(nrow(d)==5037L,identical(d$landmark,near$landmark))
for (key in c("ub_c","ub_d","ac_c","ac_d")) d[,(paste0("n_",key)):=near[[key]]]
d[,gc:=near$gc]
d[,lnref:=log1p(near$nref)]
d[,lntss:=log1p(tss_dist)]
d[,lnwidth:=log1p(width)]
d[,depth:=ncg/pmax(nref,1L)]
primary <- joint_sites()
i <- match(primary$landmark,d$landmark)
stopifnot(!anyNA(i),all(primary$center==d$center[i]))
columns <- c("f_ac_c","f_ub_c","relative_new")
extended <- primary[match(d$landmark,landmark),..columns]
d[,(columns):=extended]
d[,primary:=landmark %in% primary$landmark]
d[,A_ctrl:=e_me3_a_c]
d[,A_diff:=e_me3_a_d]
d[,B_ctrl:=e_me3_b_c]
d[,B_diff:=e_me3_b_d]

# 29h01.2  Define RNA matching and test libraries on the 25 kb grid ----
# Broad eligibility does not require regional RNA. Preserve missing
# bins. No RNA variable enters the broad weighting rule.
centers <- d[,.(chrom,start=(center%/%25000L)*25000L)]
stopifnot(!anyDuplicated(rna,by=c("chrom","start")))
index <- rna[centers,on=c("chrom","start"),which=TRUE]
values <- as.matrix(rna[index,..rna_names])
d[,rna_baseline:=ordered_mean(values[,rna_fit])]
d[,rna_held:=ordered_mean(values[,rna_held+7L]-values[,rna_held])]
print(d[,.(n=.N,missing_RNA=sum(!is.finite(rna_held))),by=primary])
saveRDS(d,file.path(out,"broad_panel.rds"))

# 29h01.3  Set the eligible summits and the original ranking order ----
# The single-bin version takes the summit with the largest adult
# control acetylation, breaking ties by its genomic coordinate.
ordered <- copy(primary)[order(-ac_c,center)]
ordered[,bin:=center%/%25000L]
most <- unique(ordered,by=c("chrom","bin"))
cohorts <- list(primary=primary$landmark,broad=d$landmark,no_new=primary[relative_new==FALSE,landmark],
     not_top=primary[me3_d<quantile(me3_d,.95),landmark],one_per_bin=most$landmark,
     holdout=primary[held==TRUE,landmark],distal=primary[tss_dist>2000L & !cgi,landmark])
membership <- rbindlist(lapply(cohorts,function(ids)data.table(landmark=ids,index=match(ids,d$landmark))),
                        idcol="population")
stopifnot(!anyNA(membership),!anyDuplicated(membership,by=c("population","landmark")))
print(membership[,.N,by=population])
write_precise(membership,file.path(out,"timing_populations.tsv.gz"))

# 29h01.4  Include all six K36 pairs in the new comparison ----
# Pair labels carry sex and animal information across the two
# assays. The earlier five-pair weights are tested separately.
rows <- match(d$row,signals$row)
stopifnot(all(signals$center[rows]==d$center))
library_panel <- function(mark) {
  columns <- c(same_tracks(mark,"ctrl",TRUE),same_tracks(mark,"mut",TRUE))
  score <- signal_log(as.matrix(signals[rows,columns,with=FALSE]))
  aperm(array(score,c(nrow(d),6L,2L)),c(1L,3L,2L))
}
both <- setNames(lapply(k36_marks,library_panel),k36_marks)
check <- k36_panels(primary,six=TRUE)
for (mark in k36_marks) stopifnot(all(both[[mark]][i,,]==check[[mark]]))
saveRDS(both,file.path(out,"timing_k36.rds"))
assay <- rbindlist(lapply(age_labels,function(age)
    data.table(age,track=age_tracks(age),rep=rep(1:4,2L),condition=rep(c("ctrl","mut"),each=4L))))
print(assay)
write_precise(assay,file.path(out,"timing_tracks.tsv"))
cat("Saved the candidate panels and sample order under",out,"\n")
