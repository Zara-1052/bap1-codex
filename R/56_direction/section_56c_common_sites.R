# 56_direction/section_56c_common_sites.R
# At which of the normal tail windows can both DNA strands be measured?
# Unit: a common CpG within any 45l gain or loss window across four screens.
# Inputs: 53g populations, 01c raw calls, 45t He counts, 46d map, 53f mm9 flags,
# 68b and 68d mm39 mapping and oriented nanopore counts.
# Outputs: 56_direction/selected/chr*.rds and tables/common.tsv
# Working directory: research/R
# Rscript 56_direction/section_56c_common_sites.R

source("56_direction/selected_sites.R")
folder <- "56_direction/selected"
tables <- "56_direction/tables"
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
age_panel <- readRDS("45_acquisition/tables/windows.rds")
he <- read.delim("45_acquisition/tables/TAB_sources.tsv")
samples <- read.delim("68_nanopore/tables/samples.tsv")
scores <- read_preferences()
stopifnot(identical(samples$sample,nano_ids))
print(orientation_scores(c(0L,1L,2L),scores))

assemble <- function(chr) {
  # 1. Keep all passing assignments. The mask is per window, so both
  # strands of every CpG share the same selection under each screen.
  grid <- word_population(chr)
  windows <- grid$windows
  groups <- do.call(cbind,grid$masks[sub("_([12][12])$","\\1",screen_labels)])
  colnames(groups) <- screen_labels
  keep <- which(rowSums(groups)>0L)
  selected <- which(grid$region %in% keep)
  index <- grid$sub[selected]
  region <- grid$region[selected]
  pos <- grid$grid[index]
  start <- windows$start[region]
  stopifnot(all(diff(pos)>0L),all(pos%/%500L==start%/%500L),
        identical(as.integer(unique(start)),as.integer(age_panel$start[age_panel$chrom==chr])))

  # 2. Technical replicates from the two mice are separate. Require five
  # valid calls on both strands in each file, and two qualifying sites
  # in the same window before measuring a within-window contrast.
  map <- read_nano_map(chr)
  stopifnot(identical(map$pos10,grid$grid) || all(map$pos10==grid$grid))
  counts <- array(0L,c(length(index),4,2,7))
  for (j in 1:4) counts[,j, , ] <- read_nano_count(chr,nano_ids[j])[index, , ,drop=FALSE]
  stopifnot(max(c(0L,counts[map$strand[index]==0L, , , ]))==0L)
  depth <- counts[, , ,1]+counts[, , ,2]+counts[, , ,3]
  usable <- rowSums(depth<5)==0L
  shared <- usable & tabulate(region[usable],nrow(windows))[region]>=2L

  # 3. Match He by its complete mm10 target grid. Keep the separate
  # exact eight-base indicator for strand-specific comparisons. On this
  # panel, total, 5mCG, 5hmCG and untyped DNA are percentages.
  prior <- readRDS(file.path("46_ring_dna/maps",paste0(chr,".rds")))
  ref <- match(pos,prior$mm10)
  stopifnot(!anyNA(ref))
  public <- he_dyads(chr,ref,he)
  exact <- readRDS(file.path("53_sequence/agreement",paste0(chr,".rds")))[index]
  grid$sub <- index
  values <- lab_measurements(chr,grid)
  lab <- aperm(array(values,c(length(index),5L,16L)),c(1,3,2))
  panel <- list(pos=as.integer(pos),region=as.integer(start),chrom=rep(match(chr,autosomes),length(pos)),
       code=grid$code[selected],shift=grid$shift[selected],grid=index-1L,
       masks=groups[region, ,drop=FALSE],lab=float32(lab),he=float32(public$value),
       depth=public$depth,exact=exact,nano=counts,nano_main=shared,labels=screen_labels)
  path <- file.path(folder,paste0(chr,".rds"))
  saveRDS(panel,path)
  cat(chr,length(index),"all tail dyads,",sum(shared),"with nanopore support\n")
  data.frame(chrom=chr,windows=length(keep),dyads=length(index),nano=sum(shared),exact=sum(exact),
          bytes=file.size(path),sha256=digest::digest(file=path,algo="sha256"))
}
parts <- parallel::mclapply(autosomes,assemble,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",parts[[bad[1]]])
support <- dplyr::bind_rows(parts)
stopifnot(sum(support$windows)==nrow(age_panel))
print(colSums(support[2:5]))
write_precise(support,file.path(tables,"common.tsv"))
cat("Saved selected CpGs and all 40 window flags in",folder,"\n")
