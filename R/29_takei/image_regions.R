# 29_takei/image_regions.R
# Exposures from the spatial study and outcomes from sequencing.
# The shared 200 kb key always includes the chromosome.
source("29_takei/spatial_inputs.R")
takei_root <- "29_takei/tables"
transfer <- file.path(takei_root,"transfer")
ensembles <- unname(ensemble)
secondary_channels <- c("H3K36me2","H3K36me3","H2AK119u1","RING1B","BRD4","JARID2","EZH2","SUZ12")
repressive <- primary_channels[1:5]
active_channels <- primary_channels[6:9]
controls <- list(H3K27me3=c("me3_c","P21","P7"),H3K27ac=c("ac_c","P21_ac","P7_ac"),
          H3K9me3=c("P21_k9","P7_k9"),H3K36me2=c("k36me2_c","P21_k36","P7_k36"),
          H3K36me3=c("k36me3_c","P21_k36tri","P7_k36tri"),H2AK119u1="ub_c",RING1B="ring_c",
          SF3A66=c("rna_c","ac_c"),"RNAPIISer5-P"=c("rna_c","ac_c"))
sequence_fields <- c("gc","cg_rate","hidden","start_count","gene_count","gene_size","exposure")
baseline_fields <- c(sequence_fields,"ac_c","ub_c","atac_c","pc_c","rna_c")
normal_fields <- c(baseline_fields,"P7","P21","P21_k36","P21_ac")
post_fields <- c(normal_fields,"ac_d","ub_d","atac_d")
common_targets <- c("me3_d","early_me3_d","age_interaction","k36me2_d","rna_d")
association_targets <- append(common_targets,"ac_d",after=4L)
required <- unique(c(post_fields,association_targets,unlist(controls,use.names=FALSE)))

# Add each cell type's signal without changing the order of the
# sequencing observations. Keep a complete-case flag separate from
# the initial 150 kb eligibility rule.
load_images <- function(mode="median") {
  lab <- readRDS(file.path(transfer,"laboratory.rds"))[eligible==TRUE]
  image <- readRDS(file.path(takei_root,paste0(mode,".rds")))
  stopifnot(!anyDuplicated(lab$bin_id),all(lab$complete),!anyDuplicated(image,by=c("bin_id","cell_type")))
  lab[,age_interaction:=me3_d-early_me3_d]
  lab[,active_period:=P21_ac-P7_ac]
  fields <- c(primary_channels,secondary_channels)
  for (cell in ensembles) {
    panel <- image[cell_type==cell]
    panel <- panel[match(lab$bin_id,bin_id)]
    for (field in c("bin_id","chrom","start","end","n_loci")) stopifnot(all(lab[[field]]==panel[[field]]))
    values <- panel[,..fields]
    stopifnot(all(is.finite(as.matrix(values))))
    setnames(values,paste(cell,fields,sep="_"))
    lab <- cbind(lab,values)
  }
  lab
}
supported_regions <- function(mode="median") {
  d <- load_images(mode)
  available <- complete.cases(d[,required,with=FALSE])
  d[available]
}

# One SD uses the population divisor n. Compare granule signal with
# the equal mean over the other four ensembles after standardizing
# each independently across the same unique regions.
spatial_z <- function(y) {
  centered <- y-mean(y)
  divide <- sqrt(mean(centered^2))
  stopifnot(all(is.finite(y)),divide>0)
  centered/divide
}
image_contrasts <- function(d) {
  stopifnot(!anyDuplicated(d$bin_id))
  extra <- list()
  for (mark in primary_channels) {
    v <- setNames(lapply(ensembles,function(cell)
      spatial_z(d[[paste(cell,mark,sep="_")]])),ensembles)
    rest <- Reduce("+",v[-1L])/(length(v)-1L)
    extra[[paste0("rest_",mark)]] <- rest
    extra[[paste0("specific_",mark)]] <- v$Granule-rest
    extra[[paste0("PminusG_",mark)]] <- v$Purkinje-v$Granule
    extra[[paste0("BminusG_",mark)]] <- v$Bergmann-v$Granule
  }
  extra$Granule_pol_vs_speckle <- spatial_z(d[["Granule_RNAPIISer5-P"]])-spatial_z(d$Granule_SF3A66)
  as.data.table(extra)
}
