# 68_tissues/section_68nt06_measured_tissues.R
# At the same CpGs, does the H association follow cortex or cerebellum?
# Unit: a matched site or same-dyad comparison in each trajectory class.
# Inputs: 68ns01 sites, 68nt02 three ACE arrays, 68nt05 cortical trajectory and 53d scores.
# Outputs: tables/cortex_index.tsv.gz, cortex_moments.rds and support by chromosome.
# Working directory: research/R
# Rscript 68_tissues/section_68nt06_measured_tissues.R

source("68_tissues/paired_tissues.R")
profile <- read_preferences()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
versions <- c("neuron","all_ACE")

# 1. Require observed levels in both reference mice, the cortical
# age series and neuronal ACE. The all_ACE sensitivity also requires
# both ESC controls. Selection on age precedes this further restriction.
measure_tissues <- function(chr) {
  d <- linked_chrom(chr)
  li <- li_panel(chr)
  stopifnot(identical(d$pos,li$pos),identical(d$start,li$start))
  ace <- joint_ace(chr,d$index)
  common <- li$supported & d$minimum>=5L & rowSums(ace[,"WT.Neuron",,2]<5L)==0
  sets <- colnames(li$masks)
  index <- products <- list()
  for (version in versions) {
    observed <- common
    if (version=="all_ACE") observed <- observed & rowSums(ace[,,,2]<5L)==0
    eligible <- usable_sites(d$region,observed)
    for (label in sets) {
      group <- sub(":.*","",label)
      key <- sub(".*:","",label)
      split_cortex <- startsWith(group,"Li_split")
      if (version=="all_ACE" && (split_cortex || grepl("_Cb_",group,fixed=TRUE))) next
      selected <- li$masks[,label]
      i <- which(eligible & selected[d$region])
      if (length(i)<2L) next
      g <- d$region[i]

      # 2. Evaluate held-out cortical early and late levels only when
      # the split supplied a separate discovery group. Never divide
      # the ACE signal by a Li bisulfite measurement in a different animal.
      roles <- li_roles(if (split_cortex) key else "00")
      target <- tissue_measurements(d,ace,i,li$rate,roles,version=="all_ACE")
      for (kind in c("dyad","strand")) {
        x <- assay_predictors(d,profile,i,kind)
        m <- tissue_products(x,target[[kind]],g,kind)
        products[[length(products)+1L]] <- m
        index[[length(index)+1L]] <- data.frame(chrom=chr,version,kind,group,split=key,
                 eligible_tiles=sum(li$good),selected_tiles=sum(selected),
                 tiles=as.integer(round(m["level","weight"])),dyads=length(i))
      }
    }
  }
  cat(chr,length(products),"sets of tissue comparisons\n")
  list(index=dplyr::bind_rows(index),products=products)
}
parts <- parallel::mclapply(autosomes,measure_tissues,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",parts[[bad[1]]])
index <- dplyr::bind_rows(lapply(parts,"[[","index"))
products <- unlist(lapply(parts,"[[","products"),recursive=FALSE,use.names=FALSE)
stopifnot(nrow(index)==length(products),!anyDuplicated(index[1:5]))
print(head(index))
write_precise(index,file.path(tissue_tables,"cortex_index.tsv.gz"))
saveRDS(list(index=index,products=products),file.path(tissue_tables,"cortex_moments.rds"))
cat("Saved",nrow(index),"tissue models in",tissue_tables,"\n")
