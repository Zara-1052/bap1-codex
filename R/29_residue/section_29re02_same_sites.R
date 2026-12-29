# 29_residue/section_29re02_same_sites.R
# Which measurements can be compared at each active gain without selecting on the outcome?
# Unit    one 4,001 bp H2AK119ub gain window, annotated with a gene only where previously eligible
# Inputs  29l0–4 connected active panel, 29m1 gene labels, 29r18 adult calls, 29ms05 counts and 29re01 profiles
# Outputs 29_residue/tables/ site_observations.tsv.gz, assay_roles.tsv, marker_arrays.rds and additional_constraints.tsv.gz
# From research/R in mariner_env run
# Rscript 29_residue/section_29re02_same_sites.R

library(data.table)
setDTthreads(1L)
source("29_residue/three_mark_inputs.R")
out <- residue_root
joint <- readRDS(file.path(joint_root,"rebalance/d.rds"))
signal <- readRDS(file.path(joint_root,"rebalance/arrays.rds"))
calibrated <- readRDS(file.path(out,"subtracted_profiles.rds"))
labels <- fread(file.path(joint_root,"methyl/connected/methyl_keys_main.tsv"))
expressed <- fread(file.path(matched_root,"methyl_disjoint_genes.tsv"))
calls <- as.data.table(tsv_decimal(file.path(endpoint_root,"raw_adult_site_map30.tsv.gz")))
counts <- readRDS(file.path(matched_root,"direct.rds"))$d

# 29re02.1  Separate genotype changes, reference levels and peak acquisition ----
# Untested sites stay in the study. A positive logFC is only a
# direction. No-call here means tested without a gain or a loss.
stopifnot(identical(signal$landmark,labels$landmark),identical(joint$landmark,labels$landmark),
         identical(calibrated$landmark,labels$landmark),!anyDuplicated(calls$landmark),
         all(labels$start==joint$center-2000L),all(labels$end==joint$center+2001L))
raw <- calls[match(labels$landmark,landmark)]
stopifnot(all(raw$primary),identical(raw$chrom,labels$chrom),all(raw$center==labels$center),
         identical(raw$new_site,joint$relative_new))
raw[,no_call:=!gain & !loss & !untested]
raw[,positive:=!is.na(logFC) & logFC>0]
raw[,negative:=!is.na(logFC) & logFC<0]
stopifnot(all(raw[,gain+loss+untested+no_call==1]),all(raw[,above+below+uncertain+untested==1]))
print(colSums(raw[,..outcomes]))
measurements <- c(outcomes,"logFC","FDR","level","endpoint_fdr","ctrl_total","mut_total")
sites <- cbind(labels[,.(landmark,chrom,center,start,end,in_760,gene,id10)],
          hidden=joint$hidden,raw[,..measurements])

# 29re02.2  One previously chosen site per expressed gene ----
# An unmapped window contributes to site-level comparisons but
# receives no gene RNA response. Broad RNA comes from the four
# reserved adult pairs at every summit, including those windows.
i <- match(sites$landmark,expressed$landmark)
stopifnot(!anyDuplicated(expressed$landmark),all(is.na(i)==(sites$in_760==0L)),
         all(expressed$id10[i[!is.na(i)]]==sites$id10[!is.na(i)]))
for (field in c("log2_adult_genotype","log2_early_genotype"))
  sites[,(field):=expressed[[field]][i]]
sites[,broad_rna:=joint$held_rna]
sites[,all_me1:=mark_changes(signal$m,1:4)]
sites[,all_tri:=mark_changes(signal$k36me3,1:6)]
sites[,all_k:=mark_changes(signal$k,1:6)]
print(sites[in_760==1L,.(landmark,gene,id10,all_me1,all_tri,all_k,logFC,below)][1:4])

# 29re02.3  Keep the direct-count extension separate from the original model ----
# The original branch uses plotting tracks. The additional
# branch also balances log2(CPM + 0.25) for the raw H2AK119ub
# and H3K27ac libraries. It never changes the nomination criteria.
base <- joint[,..matching]
base <- as.data.table(lapply(base,as.numeric))
extra <- list()
stopifnot(identical(counts$landmark,sites$landmark),all(is.finite(as.matrix(base))))
for (mark in c("ub","ac")) {
  fields <- grep(paste0("^log_",mark,"[0-9]+$"),names(counts),value=TRUE)
  y <- as.matrix(counts[,..fields])
  n <- ncol(y)%/%2L
  first <- y[,seq_len(n)]
  second <- y[,n+seq_len(n)]
  extra[[paste0(mark,"_control_raw")]] <- rowMeans(first)
  extra[[paste0(mark,"_response_raw")]] <- rowMeans(second-first)
}
extra <- as.data.table(extra)
stopifnot(identical(names(extra),extra_terms))
plans <- three_assignments()
roster <- rbindlist(lapply(seq_along(plans),function(i)assignment_key(i,plans[[i]])))
print(head(roster))
write_precise(sites,file.path(out,"site_observations.tsv.gz"))
write_precise(roster,file.path(out,"assay_roles.tsv"))
write_precise(cbind(sites[,.(landmark)],base,extra),file.path(out,"additional_constraints.tsv.gz"))
saveRDS(list(sites=sites,base=base,extra=extra,plans=plans,signal=signal[c("m","k","k36me3")],
     adjusted=calibrated$adjusted),file.path(out,"marker_arrays.rds"))
cat("Saved",nrow(sites),"site measurements,",sum(sites$in_760),"gene labels and",length(plans),"splits in",out,"\n")
