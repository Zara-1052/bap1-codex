# 56_direction/section_56h_assemble_assays.R
# Which external and pilot libraries measured each strand in the full tail population?
# Unit: one mm10 forward C, before imposing a shared coverage requirement.
# Inputs: 56c per-chromosome populations, 56d WGBS, TAB and pilot counts, 56f Li archives.
# Outputs: 56_direction/tables/paired_index.rds and paired_{WGBS,TAB,pilot,Li39,nano}.rds,
# paired_manifest.tsv and assay_coverage.tsv.
# Working directory: research/R
# Rscript 56_direction/section_56h_assemble_assays.R

suppressPackageStartupMessages(library(dplyr))
source("56_direction/paired_counts.R")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
stages <- c("WGBS","TAB","pilot","Li39")
li <- subset(read.delim(file.path(direction_tables,"li_sources.tsv")),age=="P39")
nano <- read.delim("68_nanopore/tables/samples.tsv")
samples <- lapply(c("WGBS","TAB","pilot"),function(name)
    read.delim(file.path(direction_tables,paste0("files_",name,".tsv")))$sample)
names(samples) <- stages[1:3]
samples$Li39 <- li$sample
stopifnot(identical(samples$pilot,pilot_ids),all(nano$mouse==c(2,2,3,3)),
          all(nano$tech==rep(1:2,2)),identical(samples$Li39,paste0("GSM",6346236:6346239)))

# 1. The separate 57a export is a small probability sample. This
# comparison includes all eligible CpGs across the four age screens.
pieces <- setNames(lapply(autosomes,read_selected),autosomes)
join_sites <- function(field) {
  z <- lapply(pieces,"[[",field)
  shape <- dim(z[[1L]])
  if (is.null(shape)) return(unlist(z,use.names=FALSE))
  if (length(shape)==2) return(do.call(rbind,unname(z)))
  by_chr <- lapply(z,function(x) matrix(x,nrow=nrow(x)))
  array(do.call(rbind,unname(by_chr)),c(sum(vapply(z,nrow,0L)),shape[-1]))
}
fields <- c("chrom","pos","grid","region","code","shift","masks","exact","nano_main","lab","he","depth")
panel <- setNames(lapply(fields,join_sites),fields)
stopifnot(identical(colnames(panel$masks),screen_labels),all(rowSums(panel$masks)>0),
          all(diff(panel$chrom*1e9+panel$pos)>0),all(panel$pos%/%500==panel$region%/%500))
dimnames(panel$lab) <- list(NULL,read.delim("45_acquisition/tables/libraries.tsv")$sample_id,
                           c("T","M","H","untyped","depth"))
print(head(cbind(chrom=panel$chrom,pos=panel$pos,window=panel$region,panel$masks[,1:4])))
saveRDS(panel,file.path(direction_tables,"paired_index.rds"),compress=FALSE)

# 2. A chromosome-local zero-based index refers to the entire CpG
# grid in the study. Apply the index to each library separately. AllC
# records are absent, so the Li route starts at retained strand counts.
subset_library <- function(id) {
  if (id %in% li$sample) {
    input <- li$path[match(id,li$sample)]
    if (any(li$use_raw)) stop("Regenerate the compact P39 arrays before combining new allC files")
    stopifnot(digest::digest(file=input,algo="sha256")==li$hash[match(id,li$sample)])
    called <- read_npz(input,autosomes)
  } else called <- readRDS(file.path("56_direction",paste0(id,".rds")))
  n <- length(panel$pos)
  selected <- array(0L,c(n,2L,2L))
  for (chr in autosomes) {
    region <- pieces[[chr]]
    rows <- which(panel$chrom==match(chr,autosomes))
    selected[rows,,] <- called[[chr]][region$grid+1L,,]
  }
  stopifnot(all(selected[,,1]<=selected[,,2]),min(selected)>=0)
  cat(id,sum(selected[,,2]),"observed calls\n")
  selected
}
# TAB has two lanes per animal. Sum the integer counts for a strand
# before division. Keep the pilot storage order until choosing pairs.
manifests <- measurements <- list()
for (stage in stages) {
  ids <- samples[[stage]]
  raw <- if (stage=="Li39") lapply(ids,subset_library) else
           parallel::mclapply(ids,subset_library,mc.cores=workers,mc.preschedule=FALSE)
  bad <- which(!vapply(raw,is.array,TRUE))
  if (length(bad)) stop(ids[bad[1]]," ",raw[[bad[1]]])
  animal <- if (stage=="TAB") rep(1:4,each=2) else 1:4
  name <- switch(stage,pilot=pilot_ids,Li39=ids,age_ids)
  manifests[[stage]] <- data.frame(stage,sample=ids,animal=name[animal],column=animal)
  calls <- array(0L,c(length(panel$pos),4L,2L,2L),
            dimnames=list(NULL,name,c("plus","minus"),c("m","n")))
  for (j in seq_along(ids)) calls[,animal[j],,] <- calls[,animal[j],,]+raw[[j]]
  if (stage %in% c("WGBS","TAB")) {
    # Each earlier He record pools two strands. Check before applying
    # an age-specific depth rule. An unmapped 8-mer cannot be rescued.
    row <- panel$exact
    columns <- if (stage=="WGBS") seq(1,8,2) else seq(2,8,2)
    n <- calls[row,,1,"n"]+calls[row,,2,"n"]
    m <- calls[row,,1,"m"]+calls[row,,2,"m"]
    value <- 100*m/n
    stored <- panel$he[row,columns]
    stopifnot(all(n==panel$depth[row,columns]),all(is.finite(value)==is.finite(stored)),
              max(abs(float32(value)-stored),na.rm=TRUE)==0)
  }
  for (j in 1:4) {
    depth <- calls[,j,,"n"]
    measurements[[length(measurements)+1L]] <- data.frame(stage,animal=name[j],sites=nrow(depth),
           forward=sum(depth[,1]>0),reverse=sum(depth[,2]>0),both=sum(rowSums(depth>0)==2),
           depth3=sum(rowSums(depth>=3)==2),calls=sum(depth))
  }
  saveRDS(calls,file.path(direction_tables,paste0("paired_",stage,".rds")))
}

# 3. A nanopore mouse contributes two technical libraries. The
# original support mask still requires enough calls in each library.
q <- join_sites("nano")
combined <- q[,c(1,3),,]+q[,c(2,4),,]
valid <- combined[,,,1]+combined[,,,2]+combined[,,,3]
counts <- list(T=combined[,,,1]+combined[,,,2],H=combined[,,,1],M=combined[,,,2],n=valid)
stopifnot(all(valid[panel$nano_main,,]>=10L))
for (j in 1:2) {
  depth <- valid[,j,]
  measurements[[length(measurements)+1L]] <- data.frame(stage="nano",animal=paste0("CBM",1+j),sites=nrow(depth),
           forward=sum(depth[,1]>0),reverse=sum(depth[,2]>0),both=sum(rowSums(depth>0)==2),
           depth3=sum(rowSums(depth>=3)==2),calls=sum(depth))
}
manifests$nano <- data.frame(stage="nano",sample=nano$sample,animal=paste0("CBM",nano$mouse),column=nano$mouse-1L)
saveRDS(counts,file.path(direction_tables,"paired_nano.rds"))
write_precise(bind_rows(manifests),file.path(direction_tables,"paired_manifest.tsv"))
print(bind_rows(measurements))
write_precise(bind_rows(measurements),file.path(direction_tables,"assay_coverage.tsv"))
cat(length(panel$pos),"CpGs from",length(pieces),"autosomes in",direction_tables,"\n")
