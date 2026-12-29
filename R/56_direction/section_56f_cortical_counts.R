# 56_direction/section_56f_cortical_counts.R
# Which cortical methylation observations support each orientation of the requested CpGs?
# Unit: a genomic strand at an autosomal mm10 dyad in one Li allC release.
# Inputs: 46e sample list, 46g dyad totals, 53e sequence grid, 56a targets,
# retained directional Li archives or original allC files when available.
# Outputs: tables/links_Li.rds, counts_li_{P39,P0}.tsv and li_sources.tsv.
# Working directory: research/R
# Rscript 56_direction/section_56f_cortical_counts.R

source("56_direction/selected_sites.R")
source("46_ring_dna/li_calls.R")
tables <- "56_direction/tables"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
raw <- Sys.getenv("BAP1_LI_ALLC",file.path(work,"scratch/direction/li"))
retained <- file.path(work,"retained/direction/Li")
manifest <- read.delim("46_ring_dna/tables/li_methylc_sources.tsv")
libraries <- manifest[manifest$published,]
panel <- readRDS(file.path(tables,"em_panel.rds"))
stopifnot(identical(libraries$gsm,li_samples),all(libraries$assembly=="mm10"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. The two strand rows map to the same forward C. 46g converts
# the allC base and strand to a zero-based dyad. Here keep both
# positions separate and do not move reverse counts to the plus slot.
grid <- setNames(lapply(autosomes,function(chr) {
  positions <- read_words(chr)$pos
  previous <- match(positions,read_sites(chr)$pos)
  requested <- match(panel$pos0[panel$chrom==chr],positions)
  stopifnot(!anyNA(previous),!anyNA(requested))
  list(positions=positions,previous=previous,requested=requested)
}),autosomes)
# If a raw file becomes available, stream its calls directly. The
# retained NPZ branch starts after parsing and assembly placement.
parse_cortical <- function(file) {
  con <- gzfile(file,"rt")
  on.exit(close(con))
  result <- lapply(grid,function(g) array(0L,c(length(g$positions),2L,2L)))
  repeat {
    lines <- readLines(con,n=500000L,warn=FALSE)
    if (!length(lines)) break
    d <- li_strands(lines)
    for (k in unique(d$code%%32L)) {
      z <- d[d$code%%32L==k,]
      ix <- match(z$dyad,grid[[k]]$positions)
      valid <- !is.na(ix)
      index <- cbind(ix[valid],1L+(z$code[valid]>32L))
      if (anyDuplicated(index) || any(result[[k]][cbind(index,2L)]!=0)) stop("Repeated strand record")
      result[[k]][cbind(index,1L)] <- z$m[valid]
      result[[k]][cbind(index,2L)] <- z$n[valid]
    }
  }
  result
}

# 2. Independently add the two oriented observations back to the
# earlier 46g totals at every common site. Only carry the requested
# sites on to the EM registry. Preserve coverage at both ages.
one_library <- function(i) {
  sample <- libraries$gsm[i]
  path <- file.path(raw,libraries$file[i])
  receipt <- jsonlite::read_json(file.path(retained,paste0(sample,".json")))
  stopifnot(receipt$signature$gsm==sample)
  use_raw <- file.exists(path)
  if (!use_raw) path <- file.path(retained,paste0(sample,".npz"))
  hash <- digest::digest(file=path,algo="sha256",serialize=FALSE)
  expected <- if (use_raw) receipt$signature$expected else receipt$sha256
  if (hash!=expected) stop("Identity mismatch in ",path)
  data <- if (use_raw) parse_cortical(path) else read_npz(path,autosomes)
  rows <- list()
  positions <- array(0L,c(nrow(panel),2L,2L))
  for (chr in autosomes) {
    m <- data[[chr]]
    g <- grid[[chr]]
    old <- readRDS(file.path("46_ring_dna/li",sample,paste0(chr,".rds")))
    stopifnot(nrow(m)==length(g$positions),all(m[,,1]<=m[,,2]),min(m)>=0,
              all(m[,1,]+m[,2,]==old[g$previous,]))
    n <- m[,,2]
    rows[[chr]] <- data.frame(chrom=chr,sample,sites=nrow(m),plus=sum(n[,1]>0),minus=sum(n[,2]>0),
            both=sum(pmin(n[,1],n[,2])>0),both3=sum(pmin(n[,1],n[,2])>=3),covered=sum(n),modified=sum(m[,,1]))
    positions[panel$chrom==chr,,] <- m[g$requested,,]
  }
  cat(sample,"verified both strands against 46g. Original allC available",use_raw,"\n")
  list(counts=positions,summary=do.call(rbind,rows),
       provenance=data.frame(sample,age=if (i<=4L) "P39" else "P0",use_raw,path,bytes=file.size(path),hash))
}
results <- parallel::mclapply(seq_len(nrow(libraries)),one_library,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(libraries$gsm[bad[1]]," ",results[[bad[1]]])
names(results) <- libraries$gsm
counts <- aperm(simplify2array(lapply(results,"[[","counts")),c(1L,4L,2L,3L))
saveRDS(counts,file.path(tables,"links_Li.rds"))
support <- dplyr::bind_rows(lapply(results,"[[","summary"))
provenance <- dplyr::bind_rows(lapply(results,"[[","provenance"))
for (label in c("P39","P0")) {
  use <- support$sample %in% provenance$sample[provenance$age==label]
  write_precise(support[use,],file.path(tables,paste0("counts_li_",label,".tsv")))
}
write_precise(provenance,file.path(tables,"li_sources.tsv"))
cat(nrow(panel),"dyads by",length(results),"cortical libraries in",tables,"\n")
