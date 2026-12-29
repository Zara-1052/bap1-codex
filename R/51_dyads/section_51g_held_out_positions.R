# 51_dyads/section_51g_held_out_positions.R
# Does a high 5mCG change within a gene predict a different 5hmCG
# change in other adult pools? Unit: a CpG within a region, then a region.
# Inputs: 01 common-site percentages, 51a region membership.
# Outputs: 51_dyads/ranking/*.rds, tables/{rank_inputs.tsv,rank_example.tsv,
# baseline_by_chr.tsv.gz}. Working directory: research/R
# Rscript 51_dyads/section_51g_held_out_positions.R

source("51_dyads/positions.R")
source("51_dyads/rank_sites.R")
source("shared/precision.R")
tables <- "51_dyads/tables"
folder <- "51_dyads/ranking"
dir.create(folder,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
panels <- readRDS(file.path(tables,"panels.rds"))
selected <- c("genes","P20_Q1","P20_Q5","grid","atac_gain","atac_loss","atac_other","ring_gain","ub_gain",
        "ub_loss","ub_other","ac_gain","ac_loss","frank_Early","frank_Late","frank_Both")
panels <- panels[intersect(names(panels),selected)]
edges <- c(0,10,25,50,75,90,100.11)
data.table::setDTthreads(1L)

# 1. Inspect the same gene as in 51b. The 5mCG training difference
# orders sites. The other adult batch supplies the 5hmCG difference.
trial <- read.delim(file.path(tables,"same_gene_example.tsv"))
trial$weight <- quarter_weights(rep(1,nrow(trial)),round(20*trial$m_batch1),nrow(trial))
trial$contribution <- trial$weight*trial$h_batch2
print(head(trial[order(trial$m_batch1),]))
cat("High minus low 5hmCG in batch 2",sum(trial$contribution),"points\n")
write_precise(trial,file.path(tables,"rank_example.tsv"))

# 2. Subtract each adult control from its sex- and batch-matched
# mutant. Keep both members of each pair out of the other batch.
# The separate baseline analysis needs only one control per batch
# for binning, so it retains four different held-out split choices.
measure_rank <- function(chr) {
  sites <- common_grid(chr)
  adult <- sites$value[,17:32]
  delta <- adult[,9:16]-adult[,1:8]
  ctrl_total <- round(adult[,c(1,3,5,7)]+adult[,c(2,4,6,8)],4)
  changes <- baseline <- list()
  for (panel in names(panels)) {
    x <- panels[[panel]]
    region <- x[x$chrom==chr,]
    for (window in zone_names(region)) {
      slots <- site_windows(sites$pos,region,window)
      label <- paste(panel,window)
      changes[[label]] <- rank_contrasts(chr,panel,window,region,slots,delta)
      baseline[[label]] <- baseline_bins(chr,panel,window,slots,ctrl_total,delta,edges)
    }
  }
  path <- file.path(folder,paste0(chr,".rds"))
  results <- do.call(rbind,unname(changes))
  saveRDS(results,path)
  cat(chr,nrow(results),"within-region comparisons\n")
  list(manifest=data.frame(chrom=chr,sha256=digest::digest(file=path,algo="sha256"),n=nrow(results)),
       bins=do.call(rbind,unname(baseline)))
}
results <- parallel::mclapply(autosomes,measure_rank,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",results[[bad[1]]])
manifest <- do.call(rbind,lapply(results,"[[","manifest"))
bins <- do.call(rbind,lapply(results,"[[","bins"))
saveRDS(bins,file.path(tables,"baseline_by_chr.rds"))
write_precise(manifest,file.path(tables,"rank_inputs.tsv"))
write_precise(bins,file.path(tables,"baseline_by_chr.tsv.gz"),13)
cat("Ranked positions and both weightings in",folder,"and",tables,"\n")
