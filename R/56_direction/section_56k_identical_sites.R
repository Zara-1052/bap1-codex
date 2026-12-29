# 56_direction/section_56k_identical_sites.R
# What happens on the same covered CpGs when comparing two ages or cortical genotypes?
# Unit: one mm10 CpG measured in all four mice of an assay.
# Inputs: 56h joint site index and per-mouse WGBS, TAB and Li39 calls.
# Outputs: 56_direction/tables/same_<cohort>_sums.tsv.gz and same_<cohort>_sites.rds.
# Working directory: research/R
# Rscript 56_direction/section_56k_identical_sites.R

suppressPackageStartupMessages(library(dplyr))
source("56_direction/age_pairs.R")
panel <- paired_panel()
classes <- sequence_groups(panel)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
groups <- panels

# 1. Follow sites with strong A preference measured by WGBS in all
# animals on both sides. Exchange the depth labels when reversing, too.
# For a negative direction the initial forward C becomes the other side.
study <- study_animals(panel,"WGBS")
first <- classes$Astrong
rows <- which(study$eligible & minimum_count(study$depth)>0 & first$keep & panel_mask(panel,"gain","11"))
reverse <- first$sign[rows]<0
selected <- orient_matrix(study$rate[rows,,],reverse)
n <- orient_matrix(study$depth[rows,,],reverse)
one <- age_terms(selected,n)
print(head(data.frame(pos0=panel$pos[rows],word=panel$code[rows],reverse,one[,1:6])))
print(colMeans(one[,c("change","difference","hi_difference","lo_difference")]))
cat(length(rows),"positions on all four mice in the first gain assignment\n")

# 2. The primary comparison requires at least one observation on
# each side, with no clipping of percentages. The five other depth
# and support definitions apply to two joint enzyme classes only.
one_cohort <- function(cohort) {
  study <- study_animals(panel,cohort)
  tests <- study_support(panel,study)
  sums <- selections <- list()
  for (class_name in names(classes)) {
    direction <- classes[[class_name]]
    coverage_options <- if (class_name %in% c("both","opposed")) same_site_rules else "1"
    for (coverage in coverage_options) {
      i <- which(direction$keep & tests[[coverage]])
      if (!length(i)) next
      reverse <- direction$sign[i]<0
      rate <- orient_matrix(study$rate[i,,],reverse)
      depth <- orient_matrix(study$depth[i,,],reverse)
      values <- age_terms(rate,depth)
      allowed <- if (coverage=="1") groups else c("gain","loss")
      selections[[paste(coverage,class_name)]] <- list(i=i,reverse=reverse,groups=allowed)
      for (group in allowed) for (screen in age_screens) {
        use <- which(panel_mask(panel,group,screen)[i])
        if (!length(use)) next
        chrom <- panel$chrom[i[use]]
        total <- rowsum(values[use,,drop=FALSE],chrom,reorder=TRUE)
        k <- as.integer(rownames(total))
        info <- data.frame(cohort,coverage,class_name,group,screen,chrom=autosomes[k],
                           n=tabulate(chrom,19)[k],row.names=NULL)
        sums[[length(sums)+1L]] <- data.frame(info,total,row.names=NULL)
      }
    }
    cat(cohort,class_name,length(sums),"chromosome groups so far\n")
  }
  out <- bind_rows(sums)
  saveRDS(selections,file.path(direction_tables,paste0("same_",cohort,"_sites.rds")))
  write_precise(out,file.path(direction_tables,paste0("same_",cohort,"_sums.tsv.gz")))
  nrow(out)
}
counts <- parallel::mclapply(paired_stages,one_cohort,mc.cores=min(3L,workers))
bad <- which(!vapply(counts,is.numeric,TRUE))
if (length(bad)) stop(counts[[bad[1]]])
cat("Saved",unlist(counts),"chromosome sums for",paired_stages,"in",direction_tables,"\n")
