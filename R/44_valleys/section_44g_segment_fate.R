# 44_valleys/section_44g_segment_fate.R
# If an early low region no longer covers a summit, is any of it still low?
# Unit: an eligible summit under one cutoff and pair of control assignments.
# Inputs: 44c–d segments and assignments, 46k and 46p site annotations.
# Outputs: 44_valleys/tables/fate{,_splits}.tsv.gz, fate_assignments.rds.
# Working directory: research/R
# Rscript 44_valleys/section_44g_segment_fate.R

suppressPackageStartupMessages(library(dplyr))
source("44_valleys/segment_fate.R")
source("shared/precision.R")
tables <- "44_valleys/tables"
data.table::setDTthreads(2L)
sites <- fate_sites()
regions <- readRDS(file.path(tables,"regions.rds"))
assignments <- readRDS(file.path(tables,"assignments.rds"))
cohorts <- fate_cohorts(sites)
pairs <- data.frame(group=c("R_gain","Ub_R_gain","inactive_both","active_both","active_both","Ub_R_gain"),
                    comparison=c("R_below","Ub_R_below","inactive_ub","active_ub","inactive_both","outside_Ub_gain"))

# 1. The segment and the individual base can have different fates.
# Inspect an early-only RING gain that retains some overlap elsewhere.
example <- transition(regions,assignments,1,1,30,nrow(sites))
i <- which(sites$panel=="ring" & cohorts$R_gain & example$groups$retained_part)[1]
id <- example$young_region[i]
print(sites[i,c("chrom","center","direction","ub_direction","ctrl_ac")])
print(regions[regions$id==id,c("id","chrom","start","end","n","pmeth")])
print(table(example$state[sites$panel=="ring" & cohorts$R_gain]))

# 2. Evaluate control and mutant pools that did not define the low
# regions. Preserve both marginal classes and the five exclusive fates.
measures <- maps <- jacks <- list()
for (cutoff in c(30L,50L)) for (early in 1:2) for (late in 1:2) {
  fate <- transition(regions,assignments,early,late,cutoff,nrow(sites))
  y <- as.matrix(fate_measures(sites,early,late))
  map <- data.frame(sites[c("panel","row","chrom","center")],cut=cutoff,early,late,
    state=fate$state,young_region=fate$young_region,old_region=fate$old_region,row.names=NULL)
  maps[[length(maps)+1L]] <- map
  for (panel in c("ub","ring")) for (group in names(cohorts)) {
    indices <- which(sites$panel==panel & cohorts[[group]])
    for (state in names(fate$groups)) {
      chosen <- indices[fate$groups[[state]][indices]]
      n <- length(chosen)
      header <- list(cut=cutoff,early=early,late=late,panel=panel,group=group,state=state,
                     n=n,n_total=length(indices),fraction=n/length(indices))
      row <- header
      if (n>0) {
        prior <- map$young_region[chosen]
        chr <- sites$chrom[chosen]
        values <- y[chosen,,drop=FALSE]
        avg <- colMeans(values)
        row <- c(row,list(n_chr=n_distinct(chr),n_early=n_distinct(prior[prior>=0]),
              n_25kb=n_distinct(chr,sites$center[chosen]%/%25000L)),as.list(avg),
              list(contribution=unname(avg["core_total_adult"])*n/length(indices)))
        totals <- omit_chromosome(chr,values)
        stopifnot(max(abs(totals[1, ]-avg))<1e-7)
        key <- paste(cutoff,panel,group,state)
        jacks[[key]][[paste(early,late)]] <- totals
      }
      measures[[length(measures)+1L]] <- row
    }
  }
  cat(cutoff,early,late,length(measures),"stratum estimates\n")
}
by_split <- as.data.frame(data.table::rbindlist(measures,fill=TRUE))
saveRDS(bind_rows(maps),file.path(tables,"fate_assignments.rds"))
write_precise(by_split,file.path(tables,"fate_splits.tsv.gz"))

# 3. Compare like fates within a control assignment. Summarize only when
# the four splits are represented. Omit the same chromosome on both sides.
all <- split(by_split,with(by_split,paste(cut,panel,group,state)))
summary <- list()
for (key in names(jacks)) {
  if (length(jacks[[key]])!=4L) next
  x <- all[[key]]
  header <- data.frame(x[1,c("cut","panel","group","state")],n_min=min(x$n),n_max=max(x$n),denom=x$n_total[1],
      n25_min=min(x$n_25kb),n25_max=max(x$n_25kb),fraction=mean(x$fraction),row.names=NULL)
  terms <- list(list(category="absolute",reference="",values=jacks[[key]]))
  for (label in pairs$comparison[pairs$group==header$group]) {
    other <- paste(header$cut,header$panel,label,header$state)
    if (length(jacks[[other]])==4L)
      terms[[length(terms)+1L]] <- list(category="group",reference=label,
              values=Map("-",jacks[[key]],jacks[[other]]))
  }
  if (header$state=="early_only") {
    other <- paste(header$cut,header$panel,header$group,"other_than_early_only")
    terms[[length(terms)+1L]] <- list(category="position",reference="other_than_early_only",
             values=Map("-",jacks[[key]],jacks[[other]]))
  }
  for (term in terms) {
    contribution <- if (term$category=="absolute") mean(x$contribution) else NA_real_
    summary[[length(summary)+1L]] <- data.frame(header,category=term$category,reference=term$reference,
                    contribution,fold_interval(term$values),row.names=NULL)
  }
}
effects <- bind_rows(summary)
print(filter(effects,cut==30,panel=="ring",group %in% c("R_gain","R_below"),category=="absolute",
             measure=="core_total_adult") %>% select(group,state,n_min,n_max,value,lo,hi,contribution))
write_precise(effects,file.path(tables,"fate.tsv.gz"))
cat("Saved pooled estimates and all summit states in",tables,"\n")
