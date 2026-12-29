# 29_joint/section_29j02_acquisition_frequencies.R
# How many positive responses qualify as newly detected H3K27me3 under each definition?
# Unit    a matched or broader H2AK119ub landmark, including both control- and mutant-marked positions
# Inputs  29j01 relative measurements and frozen tertiles, 29f07 independent P7 and P21 ranks
# Outputs 29_joint/tables/ joint_groups, joint_levels, site traces and group memberships for each chromosome set
# From research/R in mariner_env run
# Rscript 29_joint/section_29j02_acquisition_frequencies.R

library(data.table)
setDTthreads(1L)
source("29_joint/relative_acquisition.R")
out <- joint_root
primary <- joint_sites()
broad <- readRDS(file.path(out,"broad_relative.rds"))
public <- readRDS("29_reference/tables/normal_gain_sites.rds")
limits <- fread(file.path(out,"joint_references.tsv"))
stopifnot(identical(primary$landmark,public$landmark))
primary[,c("P21_range","P7_range"):=list(public$P21_range,public$P7_range)]
fields <- c("landmark","chrom","center","early","k36","me3_d","e_me3_d","k36me2_d","ub_d","ac_d",
 "rna_cov_change","pc_d","ref_ctrl","ref_mut","cross","cross_both","relative_new","old_obs","old_gains","old_losses",
 "Fold","P21_range","P7_range")

# 29j02.1  Keep the original overlapping classifications ----
# Membership in the primary population requires no control peak.
# The broader comparisons count control-positive sites explicitly.
groups <- function(broad,d) {
  sets <- list(active_U=broad[epi_ac & direction=="gain"],all_U=broad[direction=="gain"],
     active_other=broad[epi_ac & direction=="other"],active_down=broad[epi_ac & direction=="loss"],
     nonactive_U=broad[!epi_ac & direction=="gain"],primary=d,primary_ac_loss=d[ac_loss==TRUE],
     primary_distal=d[tss_dist>2000L & !cgi],primary_promoter=d[tss_dist<=2000L])
  for (i in 1:3) for (j in 1:3) sets[[paste0("early",i,"_k36",j)]] <- d[early==i & k36==j]
  Filter(function(x) nrow(x)>0L,sets)
}
group_counts <- function(x) {
  x[,.(n=.N,positive=sum(me3_d>0),negative=sum(me3_d<0),GT05=sum(GT05),GT1=sum(GT1),
     LTn05=sum(me3_d< -.5),both_positive=sum(positive_both),both_negative=sum(negative_both),
     cross=sum(cross),cross_both=sum(cross_both),consensus_control=sum(epi_me3),consensus_mutant=sum(epi_me3_mut),
     consensus_new=sum(relative_new),n_within_old=sum(old_obs),positive_call_at_old=sum(old_gains),
     negative_call_at_old=sum(old_losses),q10=quantile(me3_d,.10),median=median(me3_d),
     q90=quantile(me3_d,.90),avg=mean(me3_d),med_ctrl=median(ref_ctrl),med_mut=median(ref_mut),
     med_gain=median(ref_diff),ref_avg_ctrl=mean(ref_ctrl),ref_avg_mut=mean(ref_mut),ref_avg_change=mean(ref_diff),
     P12_mean=mean(e_me3_d),k36me2_mean=mean(k36me2_d),rna=mean(rna_cov_change,na.rm=TRUE),pc=mean(pc_d,na.rm=TRUE),
     Fold=mean(Fold),ac=mean(ac_d),sum_change=mean(sum_d,na.rm=TRUE),
     bodyshare=mean(protein_body),promoter=mean(tss_dist<=2000L))]
}
print(group_counts(primary[early==3L & k36==1L]))

# 29j02.2  Compare crossing threshold with acquiring a called peak ----
# Control and mutant signals are normalized within the same library
# panels. A value equal to the reference threshold counts as above.
benchmark_counts <- function(x) {
  rbindlist(lapply(seq_len(nrow(limits)),function(i) {
    cut <- limits$threshold[i]
    above <- x$ref_ctrl>=cut
    after <- x$ref_mut>=cut
    data.table(reference=limits$group[i],q=limits$quantile[i],cut,n=nrow(x),
            ctrl=sum(above),mutant=sum(after),new=sum(after & !above),reversal=sum(!after & above))
  }))
}
for (scope in c("training","holdout","all")) {
  x <- primary[chrom %in% chromosome_set(scope)]
  selections <- groups(broad[chrom %in% chromosome_set(scope)],x)
  results <- rbindlist(lapply(selections,group_counts),idcol="group")
  benchmark <- rbindlist(lapply(selections,benchmark_counts),idcol="group")
  membership <- rbindlist(lapply(selections,function(q) q[,.(landmark)]),idcol="group")
  print(results[group %in% c("primary","active_U","early3_k361","early1_k363"),
         .(group,n,positive,both_positive,consensus_new,cross,cross_both,GT1)])
  write_precise(results,file.path(out,paste0("joint_groups_",scope,".tsv")))
  write_precise(benchmark,file.path(out,paste0("joint_levels_",scope,".tsv")))
  fwrite(membership,file.path(out,paste0("joint_membership_",scope,".tsv.gz")),sep="\t")
  write_precise(x[,..fields],file.path(out,paste0("joint_sites_",scope,".tsv.gz")))
}
cat("Saved frequency and threshold comparisons under",out,"\n")
