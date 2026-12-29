# 76_tet_controls/section_76f_quality_support.R
# Do quality filters change the observed calls or which positions qualify?
# Unit: a shared dyad at fixed or policy-specific raw support.
# Inputs: 75a counts, retained TKO rescan grids, 70b tracks, 01b lab values and 76a groups.
# Outputs: 76_tet_controls/tables/quality_support_by_chrom.tsv.gz, quality_counts.tsv
# and support/quality_chr*.rds
# Working directory: research/R
# Rscript 76_tet_controls/section_76f_quality_support.R

suppressPackageStartupMessages(library(dplyr))
source("76_tet_controls/quality_sites.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
dest <- file.path(control_root,"support")
dir.create(dest,showWarnings=FALSE)
groups <- quality_panels()
cat("Alternative TKO count inputs",rescan_root(),"\n")

# 1. At each strand the two TKO assays can keep every read, omit
# the first quarter of spots or omit that quarter and retain Q20.
# Report each against the standard Q20 counts. The original rescan
# screened quality before duplicate removal for each rule.
quality_by_chromosome <- function(chr) {
  windows <- technical_windows(groups,chr)
  data <- measured(chr)
  profile <- profile_data(chr,data)
  levels <- profile_fractions(profile,single_sum=TRUE)
  published <- levels[,"tk_h"]-levels[,"wt_h"]
  lab <- (rowMeans(profile$lab[,13:16,2])-rowMeans(profile$lab[,9:12,2]))/1000
  options <- read_rescan(chr,data)
  ids <- summaries <- logs <- list()
  for (mode in read_policies) {
    raw <- lapply(options,function(option) dyad_counts(raw_policy(option,mode)))
    for (support in c("six","pooled")) {
      counts <- if (support=="six") raw else lapply(raw,pool_controls)
      compare <- quality_sets(counts)

      # 2. The retained analysis changes the TKO measurements at
      # original Q20 dyads. The all analysis additionally admits
      # newly observed dyads. Fixed requires both late-read rules.
      for (selection in names(compare)) {
        study <- compare[[selection]]
        i <- study$index
        if (!length(i)) next
        signals <- quality_effects(counts,study,published,lab)
        results <- grouped_windows(data$pos[i],signals,windows)
        meta <- list(chrom=chr,mode=mode,support=support,selection=selection)
        key <- paste(mode,support,selection)
        summaries[[key]] <- data.frame(meta,results$rows)
        logs[[key]] <- data.frame(meta,dyads=length(i),pairs=results$counts$pairs)
        ids[[key]] <- list(meta=c(meta,list(layer="dyad",control="both")),index=i,counts=results$counts)
      }
    }
  }
  saveRDS(ids,file.path(dest,paste0("quality_",chr,".rds")))
  cat(chr,length(summaries),"quality selections\n")
  list(rows=bind_rows(summaries),support=bind_rows(logs))
}

# 3. The support counts describe all selected groups. Individual
# class sizes and paired weights are calculated in 76g.
parts <- parallel::mclapply(chromosomes,quality_by_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- !vapply(parts,is.list,TRUE)
if (any(bad)) stop(chromosomes[which(bad)[1]]," ",parts[which(bad)[1]])
sums <- bind_rows(lapply(parts,"[[","rows"))
counts <- bind_rows(lapply(parts,"[[","support"))
print(counts %>% filter(mode=="r1_or_r2") %>% group_by(support,selection) %>%
        summarise(across(c(dyads,pairs),sum),.groups="drop"))
write_precise(counts,file.path(control_tables,"quality_counts.tsv"))
write_precise(sums,file.path(control_tables,"quality_support_by_chrom.tsv.gz"))
cat(nrow(sums),"quality summaries in",control_tables,"\n")
