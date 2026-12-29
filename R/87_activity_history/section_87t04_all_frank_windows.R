# 87_activity_history/section_87t04_all_frank_windows.R
# Is a loss of local enrichment visible across the broader set of DHSs?
# Unit: a Frank DNase summit × acetylation library, including unselected sites.
# Inputs: 41e Frank anchors, 20d fragment counts, 87t02 sample identities and fragments.
# Outputs: tables/frank_windows.rds, ac_samples.tsv and audit_sites.rds.
# Working directory: research/R
# Rscript 87_activity_history/section_87t04_all_frank_windows.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_history/history_counts.R")
frank <- readRDS("41_development/tables/frank/anchors.rds")
count_root <- "20_fragments/tables/site_counts"
libraries <- read.delim(file.path(history_tables,"libraries.tsv"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. The earlier fragment study (20d) already counted each core and
# its 2 kb neighborhood. Recover the intervening bases by subtraction.
# Keep independent strata for the atlas and the earlier Frank study.
panel <- readRDS(file.path(count_root,"panels.rds"))$sites |> as.data.frame()
rows <- which(panel$source=="frank")
stopifnot(all(panel$i[rows]+1L==seq_len(nrow(frank))),
          all(panel$center[rows]==frank$center),all(panel$chrom[rows]==frank$chrom))
samples <- libraries %>% filter(mark=="ac") %>%
  transmute(sample,run=run_accession,stage=age,gt=genotype,collection=date,sex,
            total_all=NA_real_,total_unique=total,sha256)
core <- near <- matrix(0L,nrow(frank),nrow(samples),dimnames=list(NULL,samples$sample))
for (i in seq_len(nrow(samples))) {
  label <- samples$sample[i]
  x <- readRDS(file.path(count_root,paste0(label,".rds")))
  core[,i] <- x[rows,"unique_500"]
  near[,i] <- x[rows,"unique_2000"]-core[,i]
  depth <- read.delim(file.path(count_root,paste0(label,".tsv")))
  stopifnot(depth$sample==label,depth$unique==samples$total_unique[i])
  samples$total_all[i] <- depth$proper
}
print(with(samples,table(stage,gt)))
write_precise(samples,file.path(history_tables,"ac_samples.tsv"))

# 2. The broad 2–10 kb flank extends beyond the nested 20d counts.
# Include promoters and masked sites at this step for a complete
# window matrix. Keep the filter as a visible flag for the next step.
positions <- frank %>% select(chrom,center,ac_class,clean,distal)
files <- file.path(history_work,libraries$fragment_file[match(samples$sample,libraries$sample)])
measure_flank <- function(i) {
  data <- read_parquet(files[i],c("ch","left","span","mapq"))
  y <- measure_history(data,positions,"ac")
  stopifnot(all(y$core==core[,i]),y$total==samples$total_unique[i],nrow(data)==samples$total_all[i])
  cat(samples$sample[i],nrow(data),"proper autosomal fragments\n")
  y$flanks
}
outer <- parallel::mclapply(seq_along(files),measure_flank,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(outer,is.numeric,TRUE))
if (length(bad)) stop(samples$sample[bad[1]]," ",outer[[bad[1]]])
far <- do.call(cbind,outer)
colnames(far) <- samples$sample
windows <- list(positions=positions,core=core,near=near,far=far)
print(head(cbind(positions,core=core[,1],near=near[,1],far=far[,1])))
saveRDS(windows,file.path(history_tables,"frank_windows.rds"))

# 3. Only the two extreme classes and the active atlas entered the
# first audit. Keep source indices and the broader 87t01 panel row.
sites <- load_history("sites") %>% mutate(full_row=row_number()) %>%
   filter(label %in% c("Early","Late","atlas"))
print(count(sites,panel,label))
saveRDS(sites,file.path(history_tables,"audit_sites.rds"))
cat(nrow(frank),"Frank centers before selection. Saved tables in",history_tables,"\n")
