# 23_active_domains/section_23f_runs.R
# What if a change in the acetylation peak flag does not split an active segment?
# Unit: a contiguous active run with a constant H2AK119ub overlay or a
# pooled class-by-overlay cell for other readable territory.
# Inputs: 20a run and BAM labels, 20b or released lab fragments, public
# library fragments and 22a labels. No segment counts from 23a are reused.
# Outputs: tables/runs/{units.rds,libraries.tsv,counts/*.rds}.
# Working directory: research/R
# Rscript 23_active_domains/section_23f_runs.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("22_ubiquitin/bin_annotations.R")
source("22_ubiquitin/library_counts.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
pair_dir <- Sys.getenv("BAP1_PAIR_DIR")
labels <- file.path(overlay_root,"labels")
out <- file.path(peak_result_dir("23_active_domains","tables"),"runs")
dir.create(file.path(out,"counts"),recursive=TRUE,showWarnings=FALSE)
public <- fread("20_fragments/tables/public_metadata.tsv",colClasses=list(character="collection_date"))

# 23f.1  Assemble the 34 required preparations from the public names ----
# The alternative analysis omits K4 control signal and only needs
# early control H3K27me3 to measure baseline occupancy.
libraries <- public[grepl("^(H2AK119ubLate|H3K27acLate|H3K27me3Late|H3K27me3EarlyCtrl)",public_name),
  .(library=public_name,srr=run_accession,assay=sub("_.*","",xml_title),
    stage=ifelse(grepl("Early",public_name),"P12","adult"),
    genotype=ifelse(grepl("Mut",public_name),"mut","ctrl"),
    date=collection_date,sex,number=as.integer(sub(".*([0-9])$","\\1",public_name)))]
setorder(libraries,assay,stage,genotype,library)
stopifnot(nrow(libraries)==34L,!anyDuplicated(libraries$library))
fwrite(libraries,file.path(out,"libraries.tsv"),sep="\t")
libraries[,input:=fcase(stage=="P12","lab_bam",assay=="H3K27me3","public_me3",default="public")]
libraries[,name:=library]
print(libraries[,.N,by=.(stage,assay,genotype)])

# 23f.2  Assign runs using only the whole-genome labels ----
# Non-active cells are used for the depth denominator and control
# contrasts. In the active set any change of overlay starts a new run.
runs <- bin_map <- list()
offset <- 0L
for (i in seq_along(mouse_autosomes)) {
  chr <- mouse_autosomes[i]
  z <- readRDS(file.path(labels,paste0(chr,".rds")))
  key <- ifelse(z$lab==4L,z$ovl,-1L)
  first <- c(1L,which(diff(key)!=0L)+1L)
  last <- c(tail(first,-1L)-1L,length(key))
  use <- key[first] >= 0
  id <- rep(-1L,length(first))
  id[use] <- offset+seq_len(sum(use))-1L
  map <- rep(id,times=last-first+1L)
  runs[[chr]] <- data.table(unit=id[use],chrom=i,b0=first[use]-1L,b1=last[use],
                             n_bins=last[use]-first[use]+1L,lab=4L,ovl=key[first[use]],kind="active_run")
  offset <- offset+sum(use)
  bin_map[[i]] <- map
}
other <- CJ(lab=setdiff(0:6,4L),ovl=0:3)
other[, c("unit","chrom","b0","b1","n_bins","kind"):=list(offset+.I-1L,0L,-1L,-1L,0L,"cell")]
for (i in seq_along(mouse_autosomes)) {
  z <- readRDS(file.path(labels,paste0(mouse_autosomes[i],".rds")))
  use <- z$lab!=4L & z$lab<7L
  k <- match(z$lab[use]*4L+z$ovl[use],other$lab*4L+other$ovl)
  bin_map[[i]][use] <- other$unit[k]
  other[,n_bins:=n_bins+tabulate(k,nbins=.N)]
  stopifnot(all((bin_map[[i]]>=0L)==(z$lab!=7L)))
}
units <- rbind(rbindlist(runs),other,use.names=TRUE)
stopifnot(all(units$unit==seq_len(nrow(units))-1L))
print(units[kind=="active_run",.(n=.N,territory_Mb=sum(n_bins)*50/1e6),by=ovl])
saveRDS(units,file.path(out,"units.rds"))

# 23f.3  Recount each unique midpoint in this alternative partition ----
# Preserve read 1 on either side in the main result. Also reproduce the
# P12 historical input in the original verifier's measurement convention.
by_unit <- function(fragments) {
  good <- fragments[mapq>=30L]
  single <- unique(good,by=c("ch","left","span"))
  position <- single$left + single$span%/%2L
  by_chr <- split(seq_len(nrow(single)),single$ch)
  counts <- integer(nrow(units))
  for (j in seq_along(mouse_autosomes)) {
    code <- bin_map[[j]]
    bin <- pmin(position[by_chr[[as.character(j)]]]%/%50L+1L,length(code))
    counts <- counts+tabulate(code[bin]+1L,nbins=nrow(units))
  }
  list(n_all=nrow(fragments),n_q30=nrow(good),n_unique=nrow(single),readable=sum(counts),counts=counts)
}
for (i in seq_len(nrow(libraries))) {
  meta <- libraries[i]
  file <- file.path(out,"counts",paste0(meta$library,".rds"))
  fragments <- library_fragments(meta,work,pair_dir)
  quantity <- list(full=by_unit(fragments))
  if (meta$stage=="P12") quantity$half <- by_unit(fragments[tlen_pos==1L])
  saveRDS(quantity,file)
  cat(format(Sys.time()),meta$library,quantity$full$readable,"readable\n")
  rm(fragments)
  gc()
}
cat("Saved direct alternative-run counts in",out,"\n")
