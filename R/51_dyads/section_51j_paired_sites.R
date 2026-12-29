# 51_dyads/section_51j_paired_sites.R
# Which CpGs can contribute to a same-element comparison of centers
# and flanks? Unit: one occurrence of a CpG in a window.
# Inputs: 51a panels and 01 common-site measurements.
# Outputs: 51_dyads/matches/*.rds, tables/conditional_inputs.tsv and
# paired_support.tsv.gz. Working directory: research/R
# Rscript 51_dyads/section_51j_paired_sites.R

source("51_dyads/positions.R")
source("shared/precision.R")
folder <- "51_dyads/matches"
tables <- "51_dyads/tables"
dir.create(folder,showWarnings=FALSE)
all_panels <- readRDS(file.path(tables,"panels.rds"))
selected <- c("atac_loss","atac_gain","ub_gain","ring_gain","ac_loss","frank_Late","frank_Early")
panels <- all_panels[intersect(names(all_panels),selected)]
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. An element with an empty center or flank cannot inform a paired
# comparison. All contributing sites together receive weight one in
# each window of each eligible element.
paired_sites <- function(chr) {
  sites <- common_grid(chr)
  support <- summary <- list()
  for (name in names(panels)) {
    region <- panels[[name]]
    region <- region[region$chrom==chr,]
    windows <- list(core=site_windows(sites$pos,region,"core"),flank=site_windows(sites$pos,region,"flank"))
    active <- windows$core$n>0 & windows$flank$n>0
    support[[name]] <- data.frame(panel=name,chrom=chr,id=region$id,center=region$center,
                       n_core=windows$core$n,n_flank=windows$flank$n,active)
    for (window in names(windows)) {
      occurrence <- windows[[window]]
      use <- active[occurrence$region]
      r <- occurrence$region[use]
      j <- occurrence$index[use]
      weight <- 1/occurrence$n[r]
      stopifnot(abs(sum(weight)-sum(active))<1e-8)
      rates <- round(sites$value[j,,drop=FALSE]*10)
      storage.mode(rates) <- "integer"
      block <- list(region=region$center[r],dyad=sites$pos[j],weight=weight,rates=rates)
      path <- file.path(folder,paste0(name,"_",chr,"_",window,".rds"))
      saveRDS(block,path)
      summary[[paste(name,window)]] <- data.frame(panel=name,chrom=chr,window,
             n=sum(active),n_site=length(r),sha256=digest::digest(file=path,algo="sha256"))
    }
  }
  cat(chr,sum(vapply(summary,function(x) x$n_site,0)),"eligible occurrences\n")
  list(sites=do.call(rbind,summary),support=do.call(rbind,support))
}

# 2. Inspect a measured flank next to its center before pooling.
first <- paired_sites("chr19")
example <- readRDS(file.path(folder,"atac_loss_chr19_flank.rds"))
print(head(data.frame(center=example$region,dyad=example$dyad,weight=example$weight,
                      control_mc_pct=example$rates[,17]/10)))
rest <- parallel::mclapply(autosomes[1:18],paired_sites,mc.cores=workers,mc.preschedule=FALSE)
blocks <- c(rest,list(first))
stopifnot(all(vapply(blocks,is.list,TRUE)))
records <- do.call(rbind,lapply(blocks,"[[","sites"))
eligibility <- do.call(rbind,lapply(blocks,"[[","support"))
print(with(eligibility,table(panel,active)))
write_precise(records,file.path(tables,"conditional_inputs.tsv"))
write_precise(eligibility,file.path(tables,"paired_support.tsv.gz"))
cat("Paired CpG observations saved in",folder,"\n")
