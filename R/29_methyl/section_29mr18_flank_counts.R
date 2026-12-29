# 29_methyl/section_29mr18_flank_counts.R
# Do direct fragment counts use the same coordinates as the measured plotting tracks?
# Unit    a clean flank on one side of one of 4,437 summits for one biological library
# Inputs  29mr17 contiguous intervals, 29c side and coding counts, 29l3 assay list, 29w01 RNA and 29w03 masks
# Outputs 29_methyl/tables/ flank_counts, library keys and receipts for initial and additional H2AK119ub analyses
# From research/R in mariner_env run
# Rscript 29_methyl/section_29mr18_flank_counts.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_regions.R")
out <- "29_methyl/tables"
coding <- "29_coding/tables"
window_dir <- "29_polycomb/tables/window_rna"
profiles <- fread("29_polycomb/tables/rebalance/libraries.tsv")
regions <- fread("29_sides/tables/side_measures.tsv.gz",select=c("landmark","chrom","center"))
flanks <- readRDS(file.path(out,"flanks.rds"))
bounds <- fread(file.path(window_dir,"mask_windows.tsv.gz"))
rna <- fread(file.path(window_dir,"window_rna_counts.tsv.gz"))
depth <- fread(file.path(window_dir,"window_rna_metadata.tsv"),dec=".")
samples <- paste0("RNAseqLate",rep(c("Ctrl","Mut"),each=7L),1:7)
depth <- depth[match(samples,sample)]
stopifnot(identical(depth$sample,samples),nrow(regions)==4437L,!anyDuplicated(regions$landmark))

# 29mr18.1  Check every preparation and normalization denominator ----
# Histones count autosomal proper-pair midpoints with both
# mate MAPQs at least 30. RNA uses overlapping pairs. A direct
# count of zero is valid in either assay.
matrices <- sheets <- list()
for (mark in c("early","adult","ac","me1","ub")) {
  folder <- if (mark=="ub") file.path(coding,"extension") else coding
  library <- fread(file.path(folder,paste0("coding_",mark,"_libraries.tsv")),colClasses=list(character="collection"))
  size <- fread(file.path(folder,paste0("side_",mark,"_depth.tsv")))
  observed <- fread(file.path(folder,paste0("side_",mark,"_counts.tsv.gz")))
  stopifnot(identical(size$key,library$key),identical(size$condition,library$condition),
     all(size$map30==library$map30),identical(observed$landmark,regions$landmark),
     identical(observed$chrom,regions$chrom))
  if (mark!="ub") stopifnot(identical(library$key,profiles[assay==mark,key]))
  matrices[[mark]] <- observed
  sheets[[mark]] <- library[,.(key,label,condition,rep,age,sex,collection,map30,assay=mark,
                 unit="proper_midpoint",denominator=map30,normalization="autosomal_MAPQ30")]
}
rna_key <- depth[,.(key=sample,label=sample,condition=rep(c("ctrl","mut"),each=7L),
            rep=rep(1:7,2L),age=as.character(age_days),sex,assay="nuclear_RNA",
            unit="overlapping_pair",denominator=effective,normalization="25kb_TMM")]
print(rna_key[1:2])

# 29mr18.2  Verify the two coordinate systems before combining counts ----
for (stage in c("initial","ub")) {
  assays <- if (stage=="ub") names(sheets) else setdiff(names(sheets),"ub")
  roster <- rbind(rbindlist(sheets[assays]),rna_key,fill=TRUE)
  stopifnot(!anyDuplicated(roster$key))
  parts <- list()
  for (band in c("near","outer")) for (label in c("left","right")) {
    d <- flanks[in_4437 & region==band & side==label][match(regions$landmark,landmark)]
    t <- rna[region==band & side==label][match(d$landmark,landmark)]
    check <- bounds[region==band & panel==label][match(d$landmark,key)]
    stopifnot(identical(d$landmark,regions$landmark),all(d$complete))
    for (field in c("chrom","start","end"))
      stopifnot(all(d[[field]]==t[[field]]),all(d[[field]]==check[[field]]))
    data <- d[,.(landmark,chrom,center,region,side,start,end)]
    for (mark in assays) {
      ids <- sheets[[mark]]$key
      fields <- paste("map30",band,label,ids,sep="_")
      data[,(ids):=matrices[[mark]][,fields,with=FALSE]]
    }
    data[,(samples):=t[,samples,with=FALSE]]
    stopifnot(identical(names(data)[-(1:7)],roster$key))
    counts <- as.matrix(data[,roster$key,with=FALSE])
    stopifnot(min(counts)>=0,all(counts==floor(counts)))
    parts[[length(parts)+1L]] <- data
  }

  # 29mr18.3  Keep the extra 12 H2AK119ub preparations distinct ----
  table <- rbindlist(parts)
  stopifnot(nrow(table)==4L*nrow(regions),!anyDuplicated(table,by=c("landmark","side","region")))
  files <- c(paste0("flank_counts_",stage,".rds"),paste0("flank_libraries_",stage,".tsv"))
  paths <- file.path(out,files)
  saveRDS(table,paths[1L])
  write_precise(roster,paths[2L])
  stopifnot(identical(as.data.frame(table),as.data.frame(readRDS(paths[1L]))))
  proof <- data.table(name=files,size=file.size(paths),sha256=fingerprint(paths))
  write_precise(proof,file.path(out,paste0("flank_counts_",stage,"_inventory.tsv")))
  cat(stage,nrow(table),"regions",nrow(roster),"libraries saved in",out,"\n")
}
