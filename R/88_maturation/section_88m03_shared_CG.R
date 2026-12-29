# 88_maturation/section_88m03_shared_CG.R
# Can the two laboratory releases and external profiles be placed on the same CpGs?
# Unit: one mm10 dyad, represented by the plus-strand C, in the union of selected neighborhoods.
# Inputs: 01b–c rates and counts, 45a pool keys, 60d–e mature counts and 62k mapped Laas reads.
# Outputs: sites/cg_chr*.rds, sites/cg_classes.rds, tables/grid.tsv, grid_losses.tsv and mature_input.tsv.
# Working directory: research/R
# Rscript 88_maturation/section_88m03_shared_CG.R

source("88_maturation/maturation_sites.R")
panel <- load_mature("panel")
libraries <- read.delim("45_acquisition/tables/libraries.tsv")
expected <- read.delim("45_acquisition/tables/tiles.tsv")
atlas <- readRDS("60_composition/tables/atlas_grid.rds")
lookup <- read.delim("60_composition/tables/atlas_grid.tsv")
counts <- read.delim("60_composition/tables/reference_counts.tsv")
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. Mature nuclei were mapped on the rounded-track grid. The
# younger references used positions still supported by every
# integer library. Audit the lost coordinates before restricting.
one_chromosome <- function(i) {
  chr <- mature_chrom[i]
  p <- panel[panel$chrom==chr,]
  sites <- read_sites(chr)
  keep <- which(sites$common)
  pos <- sites$pos[keep]
  atlas_index <- lookup$first[i]:lookup$last[i]
  genome_rows <- sum(lookup$all_sites[seq_len(i-1L)])+keep
  stopifnot(lookup$chrom[i]==chr,all(atlas$slot[genome_rows]==atlas_index),
            all(atlas$reference[genome_rows]==i*atlas$step+pos))
  chosen <- near_any(pos,p$center)
  index <- which(chosen)
  valid <- rep(TRUE,length(pos))
  values <- missing <- list()
  for (age in c("P12","adult")) {
    raw <- read_counts(age,chr)
    ids <- libraries$sample_id[libraries$stage==age]
    stopifnot(identical(dimnames(raw)[[2]],ids))
    modified <- raw[keep,,"num_modC"]
    depth <- modified+raw[keep,,"num_C"]
    valid <- valid & rowSums(depth<=0)==0
    excluded <- which(depth==0,arr.ind=TRUE)
    if (nrow(excluded)) missing[[age]] <- data.frame(chrom=chr,position=pos[excluded[,1]],
         pool=ids[excluded[,2]],atlas_row=atlas_index[excluded[,1]],in_panel=chosen[excluded[,1]])
    values[[age]] <- at_sites(modified[index,,drop=FALSE],depth[index,,drop=FALSE])
  }
  lab <- cbind(values$P12,values$adult)
  colnames(lab) <- dna_columns
  ok <- valid[index]
  stopifnot(sum(valid)==expected$dyads[match(chr,expected$chrom)],all(complete.cases(lab)==ok))

  # 2. The Laas dyads are in updated-grid order. Only the mapped
  # rows supply counts. Keep age-specific denominators for testing
  # minimum reference coverage after the join.
  source <- readRDS(file.path("62_mixture_critique/tables/mapped",paste0(chr,".rds")))
  stopifnot(identical(source$ages,c("P7","P21")),all(source$pos10==pos[valid]))
  young <- depth <- matrix(0L,length(index),2L,dimnames=list(NULL,source$ages))
  ref <- which(chosen[valid])
  young[ok,] <- source$counts[ref,,"modified"]
  depth[ok,] <- source$counts[ref,,"depth"]
  stopifnot(all(source$strand[ref]!=0 | rowSums(depth[ok,,drop=FALSE])==0))
  data <- list(pos=pos[index],valid=ok,atlas_index=atlas_index[index],lab=lab,
               laas=at_sites(young,depth),depth=depth)
  saveRDS(data,file.path(mature_sites,paste0("cg_",chr,".rds")))
  cat(chr,length(pos),"atlas dyads,",sum(valid),"after integer support,",sum(chosen),"near centers\n")
  list(summary=data.frame(chrom=chr,atlas=length(pos),valid=sum(valid),near=sum(chosen),usable=sum(ok)),
       missing=do.call(rbind,missing),indices=atlas_index[index])
}
chromosomes <- parallel::mclapply(seq_along(mature_chrom),one_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(chromosomes,is.list,TRUE))
if (length(bad)) stop(mature_chrom[bad[1]]," ",chromosomes[[bad[1]]])
summary <- do.call(rbind,lapply(chromosomes,"[[","summary"))
excluded <- do.call(rbind,lapply(chromosomes,"[[","missing"))
write_precise(summary,file.path(mature_tables,"grid.tsv"))
write_precise(excluded,file.path(mature_tables,"grid_losses.tsv"))
print(head(excluded))

# 3. Use independent preparation halves as a sensitivity analysis,
# or pool their counts before computing the mature percentage. Do
# not average percentages across halves with unequal read depths.
ordered <- unlist(lapply(chromosomes,"[[","indices"),use.names=FALSE)
one_class <- function(category) {
  halves <- lapply(0:1,function(h) {
    file <- file.path("60_composition/counts",paste0(category,"_",h,".rds"))
    x <- readRDS(file)
    key <- counts$category==category & counts$half==h
    stopifnot(nrow(x)==sum(summary$atlas),sum(x[,1])==sum(counts$m[key]),sum(x[,2])==sum(counts$n[key]))
    list(values=x[ordered,,drop=FALSE],record=data.frame(category,half=h,path=file,bytes=file.size(file),
           sha256=digest::digest(file=file,algo="sha256",serialize=FALSE)))
  })
  pair <- halves[[1]]$values+halves[[2]]$values
  rates <- matrix(at_sites(pair[,1],pair[,2]),ncol=1L,dimnames=list(NULL,category))
  if (category=="Granule") for (h in 0:1) {
    a <- halves[[h+1L]]$values
    rates <- cbind(rates,at_sites(a[,1],a[,2]))
    colnames(rates)[h+2L] <- paste0("g",h)
  }
  list(rate=rates,input=rbind(halves[[1]]$record,halves[[2]]$record))
}
mature <- parallel::mclapply(mature_cells,one_class,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(mature,is.list,TRUE))
if (length(bad)) stop(mature_cells[bad[1]]," ",mature[[bad[1]]])
reference <- do.call(cbind,lapply(mature,"[[","rate"))
saveRDS(list(index=ordered,percent=reference),file.path(mature_sites,"cg_classes.rds"))
write_precise(do.call(rbind,lapply(mature,"[[","input")),file.path(mature_tables,"mature_input.tsv"))
cat(sum(summary$atlas)-sum(summary$valid),"excluded dyads and",length(ordered),"panel positions in",mature_sites,"\n")
