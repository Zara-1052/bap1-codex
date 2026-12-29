# 29_residue/section_29re06_confirmed_profiles.R
# How often do all three changes recur in unused pairs, and how do H3K27me3 and RNA behave there?
# Unit    an initial nomination, confirmation, majority across splits or all-library classification
# Inputs  29re03 measured cells and assignment counts, 29re05 site summaries
# Outputs 29_residue/tables/ confirmed_counts.tsv and ordered confirmed_genes.tsv for both versions
# From research/R in mariner_env run
# Rscript 29_residue/section_29re06_confirmed_profiles.R

library(data.table)
setDTthreads(1L)
source("29_residue/three_mark_inputs.R")
out <- residue_root
choices <- c("first_arm","confirmed","profile_all","majority")
count_fields <- c(outcomes,"increase_below","above_twofold_below")

# 29re06.1  Require confirmation by the original three numerical thresholds ----
# A second definition requires more than half of the 144
# rotations. A third uses the full-library means and does not
# reserve an independent check.
for (phase in periods) {
  prefix <- file.path(out,paste0("residue_",phase,"_"))
  d <- fread(paste0(prefix,"sites.tsv.gz"))
  first <- fread(paste0(prefix,"first_counts.tsv"))
  stopifnot(!anyDuplicated(d$landmark),!anyDuplicated(d[in_760==1L,id10]),!anyNA(d[,..outcomes]))
  for (limit in names(cuts)) {
    assign <- three_groups(d$use_me1,d$use_tri,d$use_k,cuts[[limit]])
    check <- three_groups(d$held_me1,d$held_tri,d$held_k,cuts[[limit]])
    for (arm_name in c(residue_arms,"other")) {
      keep <- assign==arm_name
      row <- first[cut==limit & arm==arm_name]
      stopifnot(nrow(row)==1L,sum(keep)==row$n)
      if (arm_name!="other") stopifnot(sum(keep & check==arm_name)==row$reselected)
      stopifnot(all(colSums(d[keep,..outcomes])==unlist(row[,..outcomes])))
    }
  }
  d[,first_arm:=three_groups(use_me1,use_tri,use_k,cuts$nominal)]
  tested <- three_groups(d$held_me1,d$held_tri,d$held_k,cuts$nominal)
  d[,confirmed:=fifelse(first_arm==tested,first_arm,"other")]
  d[,majority:=fcase(verified_higher>72,"higher",verified_lower>72,"lower",default="other")]
  stopifnot(identical(d$profile_all,three_groups(d$all_me1,d$all_tri,d$all_k,cuts$nominal)))
  d[,increase_below:=gain & below]
  d[,above_twofold_below:=large_gain & below]
  d[,any_down_rna:=log2_adult_genotype<0]
  print(table(first=d$first_arm,confirmed=d$confirmed))

  # 29re06.2  Count every H3K27me3 category before restricting to expressed genes ----
  # Unresolved levels and count-filter failures have different
  # interpretations. The RNA direction here has no FDR requirement.
  summaries <- list()
  for (scope in c("sites","genes")) {
    x <- if (scope=="sites") d else d[in_760==1L]
    for (field in choices) for (label in c(residue_arms,"other")) {
      group <- x[which(x[[field]]==label)]
      stat <- data.table(scope,selection=field,group=label,n=nrow(group),median_change=median(group$logFC,na.rm=TRUE),
         median_control_reads=median(group$ctrl_total),median_mutant_reads=median(group$mut_total),
         median_level=median(group$level,na.rm=TRUE),mean_rna_25kb=mean(group$broad_rna),
         gene_RNA=if (scope=="genes") mean(group$log2_adult_genotype) else NA_real_,
         negative_RNA=if (scope=="genes") sum(group$any_down_rna) else NA_integer_)
      counts <- as.data.table(lapply(group[,..count_fields],sum))
      summaries[[length(summaries)+1L]] <- cbind(stat,counts)
    }
  }
  results <- rbindlist(summaries)
  stopifnot(all(results[,n==gain+loss+no_call+untested]),all(results[,n==below+above+uncertain+untested]))
  print(results[selection=="confirmed",.(scope,group,n,gain,loss,no_call,untested,below,negative_RNA)])
  write_precise(results,paste0(prefix,"confirmed_counts.tsv"))

  # 29re06.3  Keep the ordering independent of RNA or H3K27me3 ----
  panel <- d[in_760==1L]
  panel[,confirmations:=pmax(verified_higher,verified_lower)]
  panel <- panel[base::order(confirmed,-confirmations,landmark,method="radix")]
  write_precise(panel,paste0(prefix,"confirmed_genes.tsv"))
  cat(phase,nrow(panel),"gene classifications in",out,"\n")
}
