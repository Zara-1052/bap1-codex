# 62_mixture_critique/section_62n_deposited_offsets.R
# Which strand and base carry the authors' separate 5hmC and 5mC values?
# Unit    A measured base offset at an isolated mm10 CpG, on the whole genome or selected sites.
# Inputs  60d atlas grid, 45a chromosome lengths, 62a CpGs, 62j deposited BigWig tracks.
# Outputs 62_mixture_critique/tables/geo_{offset,pair,overlap}*.tsv and deposited.rds.
# From research/R in mariner_env run   Rscript 62_mixture_critique/section_62n_deposited_offsets.R

source("62_mixture_critique/dna_inputs.R")
source("62_mixture_critique/geo_offsets.R")
reference <- readRDS("60_composition/tables/atlas_grid.rds")
sizes <- read.delim("45_acquisition/tables/tiles.tsv")
tracks <- read.delim(file.path(out,"laas_tracks.tsv"))
paths <- file.path(work,"retained/mixture_critique",tracks$track)
dyads <- readRDS(file.path(out,"dyads.rds"))
windows <- readRDS(file.path(out,"windows.rds"))
site_chr <- windows$chrom[dyads$index]
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
stopifnot(identical(tracks$sample,paste0("GSM",9705183:9705186)),all(vapply(paths,sha,"")==tracks$sha256),
          all(diff(reference$reference)>0))

# 1. A neighboring CpG could mimic a coordinate shift. Require more than
# four bases to either adjacent CpG before comparing offsets −2 to +3.
measure_chromosome <- function(number) {
  chr <- autosomes[number]
  size <- sizes$basepairs[match(chr,sizes$chrom)]
  first <- number*reference$step
  pos <- reference$reference[reference$reference>=first & reference$reference<first+reference$step]-first
  distance <- diff(c(-100,pos,size+100))
  stopifnot(all(distance>=2L))
  clean <- head(distance,-1L)>4L & tail(distance,-1L)>4L & pos>=2 & pos+3<size
  isolated <- pos[clean]
  selected <- dyads$pos[site_chr==number]
  stopifnot(all(selected %in% pos))
  # Read the union once. The analysis of sums in 62n2 requires all
  # selected positions, including those which fail the spacing rule.
  query <- sort(unique(c(isolated,selected)))
  values <- at_positions(chr,size,query,paths)
  at_isolated <- values[match(isolated,query),,,drop=FALSE]
  label <- isolated %in% selected
  cat(chr,length(isolated),"isolated,",sum(label),"in the selected grid\n")
  list(genome=offset_summary(at_isolated,"genome",chr),
       direction=offset_summary(at_isolated[label,,,drop=FALSE],"direction",chr),
       selected=values[match(selected,query),,as.character(-1L:2L),drop=FALSE])
}
measurements <- parallel::mclapply(1:19,measure_chromosome,mc.cores=workers,mc.preschedule=TRUE)
bad <- which(!vapply(measurements,is.list,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",measurements[[bad[1]]])

# 2. Add counts and signal across chromosomes. Do not average ratios
# from differently sized chromosomes. Preserve each denominator.
keys <- list(offset=c("track","offset"),pair=c("age","h_offset","m_offset"),
             overlap=c("age","shift","h_position"))
for (name in names(keys)) {
  by_chr <- do.call(rbind,lapply(measurements,function(d) rbind(d$genome[[name]],d$direction[[name]])))
  fields <- c("group",keys[[name]])
  numeric <- setdiff(names(by_chr),c(fields,"chrom"))
  all <- aggregate(by_chr[numeric],by_chr[fields],sum)
  all <- all[do.call(order,c(all[fields],method="radix")),]
  write_precise(by_chr,file.path(out,paste0("geo_",name,"_chrom.tsv")))
  write_precise(all,file.path(out,paste0("geo_",name,".tsv")))
  if (name=="offset") print(subset(all,group=="genome" & offset %in% 0:2))
}
deposited <- array(NA_real_,c(length(site_chr),4L,4L),dimnames=list(NULL,track_labels,as.character(-1L:2L)))
for (k in 1:19) deposited[site_chr==k,,] <- measurements[[k]]$selected
stopifnot(min(deposited,na.rm=TRUE)>= -100,max(deposited,na.rm=TRUE)<=100)
print(apply(is.finite(deposited),2:3,sum))
saveRDS(deposited,file.path(out,"deposited.rds"))
cat("Saved the four tracks at",length(site_chr),"candidate CpGs and offset counts to",out,"\n")
