# 68_tissues/section_68nt08_ending_levels.R
# Is the tissue-specific H slope associated with where the trajectory ends?
# Unit: one eligible 500 bp window assigned to an age group and a late 5-point band.
# Inputs: 68ns01, 53g, 68nt02 neuronal ACE, 68nt05 Li and chromosome assignments.
# Outputs: tables/endpoint_index.tsv, endpoint_moments.rds and example_endpoints.tsv.gz.
# Working directory: research/R
# Rscript 68_tissues/section_68nt08_ending_levels.R

source("68_tissues/endpoint_windows.R")
data.table::setDTthreads(1L)
profile <- read_preferences()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
tissues <- c("cortex","cerebellum")

# 1. Derive just one set of site measurements for each window,
# independent of both the screen and the state to be matched.
measure_endpoints <- function(chr) {
  d <- linked_chrom(chr)
  li <- li_panel(chr)
  lab <- readRDS(file.path("53_sequence/populations",paste0(chr,".rds")))$windows
  stopifnot(identical(lab$start,d$start),identical(d$pos,li$pos))
  lab_means <- as.matrix(lab[paste0("total",0:15)])
  ace <- ace_counts(chr,"WT.Neuron")[d$index,,]
  eligible <- li$supported & li$good[d$region] & d$minimum>=5 &
              pmin(ace[,1,2],ace[,2,2])>=5
  sites <- which(usable_sites(d$region,eligible))
  windows <- within_tiles(d,sites,ace,profile)
  keep <- windows$tile
  stopifnot(all(lab$wide[keep]),min(li$n[keep])>=5L)
  index <- blocks <- examples <- list()

  # 2. Assign the window twice. Late bins and age groups both use
  # screening controls. Held-out controls quantify residual imbalance.
  for (key in age_screens) {
    cortex <- age_states(li$means,li_roles(key))[keep,]
    cerebellum <- age_states(lab_means,lab_roles(key))[keep,]
    for (tissue in tissues) {
      states <- if (tissue=="cortex") cortex else cerebellum
      selected <- endpoint_bands(states)
      if (tissue=="cerebellum") {
        stopifnot(all(selected$members==d$masks[keep,paste(endpoint_arms,key,sep="_")]))
      }
      if (chr=="chr14" && key=="11") {
        examples[[tissue]] <- data.frame(chrom=chr,start=d$start[keep],tissue,split=key,
             dyads=windows$n,states,group=endpoint_arms[selected$arm],lower=5L*selected$band)
      }
      use <- which(!is.na(selected$cell))
      values <- cbind(tiles=1,dyads=windows$n,states,windows$values)
      totals <- grouped_totals(selected$cell[use],values[use,],60L)
      dim(totals) <- c(20,3,ncol(values))
      array <- aperm(totals,c(2,1,3))
      dimnames(array) <- list(endpoint_arms,as.character(seq(0,95,5)),NULL)
      blocks[[length(blocks)+1L]] <- array
      index[[length(index)+1L]] <- data.frame(chrom=chr,tissue,split=key,tiles=length(keep),dyads=sum(windows$n))
    }
  }
  cat(chr,length(keep),"windows,",length(sites),"shared CpGs\n")
  list(index=dplyr::bind_rows(index),values=blocks,examples=dplyr::bind_rows(examples))
}
parts <- parallel::mclapply(autosomes,measure_endpoints,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",parts[[bad[1]]])
index <- dplyr::bind_rows(lapply(parts,"[[","index"))
values <- unlist(lapply(parts,"[[","values"),recursive=FALSE,use.names=FALSE)
examples <- dplyr::bind_rows(lapply(parts,"[[","examples"))
print(with(examples,table(tissue,group,useNA="ifany")))
write_precise(index,file.path(tissue_tables,"endpoint_index.tsv"))
write_precise(examples,file.path(tissue_tables,"example_endpoints.tsv.gz"))
saveRDS(list(index=index,values=values),file.path(tissue_tables,"endpoint_moments.rds"))
cat("Saved",nrow(index),"chromosome-by-screen summaries in",tissue_tables,"\n")
