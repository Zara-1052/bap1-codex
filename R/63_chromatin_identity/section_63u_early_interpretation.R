# 63_chromatin_identity/section_63u_early_interpretation.R
# How sensitive was the first intact-versus-deleted interpretation to fragment selection?
# Unit    One library divided by other controls of its mark and stage.
# Inputs  63s coverage (three policies) and 63t RING1B read counts.
# Outputs 63_chromatin_identity/initial/{retention,retention_changes,pooled_mutants}.tsv.
# From research/R run   Rscript 63_chromatin_identity/section_63u_early_interpretation.R

source("shared/precision.R")
out <- "63_chromatin_identity/initial"
coverage <- read.delim(file.path(out,"fragment_coverage.tsv"))
ring <- read.delim(file.path(out,"ring1b_reads.tsv"))
data.table::setDTthreads(1L)

# 1. Separate P12 from adult in the reference. The first mark summary
# in 63s had pooled the ages and retained each RING1B index separately.
coverage$mark <- sub("(Early|Late)?(Ctrl|Mut|ctrl|mut)[0-9]*$","",coverage$library)
coverage$mark[startsWith(coverage$library,"RING1B")] <- "RING1B"
early <- grepl("Early",coverage$library)
coverage$mark[early] <- paste0(coverage$mark[early],"_P12")
coverage$counts <- "parquet_fragments"
reads <- data.frame(counts="bam_reads",mark="RING1B_bam_reads",library=ring$bam,
                    genotype=ifelse(grepl("_mut_",ring$bam),"mut","ctrl"),
                    date=NA_character_,core=ring$q30_core,flank=ring$q30_flank)

# 2. The initial interval conditioned only on the test library's
# core-plus-flank total. Transform Clopper–Pearson endpoints to odds.
# The reference was treated as known, so this interval cannot describe
# the same uncertainty as the two-row conditional calculation in 63i.
initial_retention <- function(d) {
  fields <- c("counts","mark","library","genotype","date","core","flank")
  x <- d[order(d$mark,method="radix"),fields]
  ctr <- x$genotype=="ctrl"
  total <- function(z) ave(z*ctr,x$mark,FUN=sum)-z*ctr
  x$ref_core <- total(x$core)
  x$ref_flank <- total(x$flank)
  x <- x[x$ref_core>0 & x$ref_flank>0,]
  reference <- x$ref_core/x$ref_flank
  lo <- hi <- numeric(nrow(x))
  nonzero <- x$core>0
  lo[nonzero] <- qbeta(.025,x$core[nonzero],x$flank[nonzero]+1)
  below <- x$flank>0
  hi[!below] <- 1
  hi[below] <- qbeta(.975,x$core[below]+1,x$flank[below])
  x$retention <- ifelse(below,(x$core/x$flank)/reference,NA_real_)
  x$ret_lo <- (lo/(1-lo))/reference
  x$ret_hi <- (hi/(1-hi))/reference
  x
}
old <- rbind(initial_retention(subset(coverage,version=="historical")),initial_retention(reads))
write_precise(old,file.path(out,"retention.tsv"))
print(subset(old,library=="H2AK119ubLateCtrl3"))

# 3. Hold the formula fixed while restoring both fragment orientations
# and then collapsing physical duplicates. Public adult fragment data
# had both orientations throughout, even when their duplicates remained.
versions <- c("historical","all","collapsed")
compared <- pooled <- list()
for (policy in versions) {
  rows <- initial_retention(coverage[coverage$version==policy,])
  rows$policy <- policy
  compared[[policy]] <- rows
  groups <- c("H2AK119ub","H3K27ac","H3K27me1","H2AK119ub_P12","H3K27ac_P12")
  pooled[[policy]] <- do.call(rbind,lapply(groups,function(group) {
    cases <- subset(rows,mark==group & genotype=="mut")
    controls <- subset(rows,mark==group & genotype=="ctrl")
    data.frame(policy,mark=group,mut_core=sum(cases$core),mut_flank=sum(cases$flank),
      ctrl_core=sum(controls$core),ctrl_flank=sum(controls$flank),
      pooled_retention=(sum(cases$core)/sum(cases$flank))/(sum(controls$core)/sum(controls$flank)))
  }))
}
pooled <- do.call(rbind,pooled)
all_counts <- do.call(rbind,compared)
print(pooled)
print(subset(all_counts,library %in% c("H2AK119ubLateCtrl3","H3K27me3EarlyCtrl2"),
   c(library,policy,core,flank,retention,ret_lo,ret_hi)))
write_precise(all_counts,file.path(out,"retention_changes.tsv"))
write_precise(pooled,file.path(out,"pooled_mutants.tsv"))

# 4. Compare per-library shifts in estimates, widths and exclusions of
# unity. None of these indicators authorizes changing an animal record.
measures <- do.call(rbind,lapply(versions[-1],function(policy) {
  earlier <- compared$historical
  later <- compared[[policy]]
  stopifnot(identical(earlier$library,later$library))
  data.frame(library=earlier$library,mark=earlier$mark,policy,
    delta=later$retention-earlier$retention,
    width_before=earlier$ret_hi-earlier$ret_lo,width_after=later$ret_hi-later$ret_lo,
    excludes_one_before=earlier$ret_lo>1 | earlier$ret_hi<1,
    excludes_one_after=later$ret_lo>1 | later$ret_hi<1)
}))
print(with(measures,table(policy,excludes_one_before,excludes_one_after)))
write_precise(measures,file.path(out,"retention_impact.tsv"))
cat("Saved initial estimates and selection changes to",out,"\n")
