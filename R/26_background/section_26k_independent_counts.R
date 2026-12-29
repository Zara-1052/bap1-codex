# 26_background/section_26k_independent_counts.R
# Are active-site and domain comparisons supported by the same fragments?
# Unit: an autosomal fragment grouped by endpoint, assay and control annotation.
# Inputs: 25d registrations, 20a public names, public fragments, complete
# 20b pairs in BAP1_PAIR_DIR and 26j domain and interval labels.
# Outputs: tables/compartment/counts/*.rds with historical positive-TLEN,
# both signs using read-1 quality, and both signs using both mate qualities.
# Working directory: research/R
# Rscript 26_background/section_26k_independent_counts.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("22_ubiquitin/bin_annotations.R")
source("22_ubiquitin/library_counts.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
pairs <- Sys.getenv("BAP1_PAIR_DIR",file.path(Sys.getenv("TMPDIR",tempdir()),"bap1_pairs"))
root <- file.path(peak_result_dir("26_background","tables"),"compartment")
out <- file.path(root,"counts")
dir.create(out,showWarnings=FALSE)
key <- fread("25_assays/tables/library_key.tsv",na.strings="NA")
public <- fread("20_fragments/tables/public_metadata.tsv",colClasses=list(character="collection_date"))
focus <- Sys.getenv("BAP1_CHROMATIN_SAMPLES")

# 26k.1  Use the laboratory name to distinguish the 260430 batch ----
# Its first pair of interest used indices 9 and 10. It is the fourth
# selected pair but has the historical file label 260430_pair5.
libraries <- key[mark %in% c("me3","me1","ring1b") | (mark=="ub" & stage=="adult")]
libraries[,review:=paste(mark,tolower(stage),sep="_")]
libraries[,review_unit:=fifelse(mark=="ring1b",paste0("pair",number,"_",date),date)]
libraries[,verifier_unit:=fifelse(review=="me3_adult",paste0("p",number),unit)]
expected <- public[match(libraries$srr,run_accession)]
bad <- which(libraries$mark!="ring1b" & (is.na(expected$public_name) |
             libraries$name!=expected$public_name | libraries$date!=expected$collection_date))
if (length(bad)) {
  print(libraries[bad])
  stop("Name or collection date disagrees with registration")
}
stopifnot(!anyDuplicated(libraries$library),!anyDuplicated(libraries$name))
if (nzchar(focus)) libraries <- libraries[library %in% strsplit(focus,",",fixed=TRUE)[[1L]]]
print(libraries[, .N,by=.(review,input)])
stopifnot(nrow(libraries)>0L)
index <- lapply(mouse_autosomes,function(chr) readRDS(file.path(root,"labels",paste0(chr,".rds"))))
territory <- readRDS(file.path(root,"territory.rds"))
intervals <- readRDS(file.path(root,"exact_intervals.rds"))
readable <- territory$cls!=0L & !territory$gap
stopifnot(all(territory$id==seq_len(nrow(territory))))

# 26k.2  Recheck active hits at the exact midpoint ----
# The verifier kept the 50 bp bin's readability but reassigned activity
# and DiffBind overlap using the fragment's exact central base. For an
# even span select the right of the two central bases.
inside_peak <- function(pos,bed) {
  if (!length(bed)) return(rep(FALSE,length(pos)))
  j <- findInterval(pos,IRanges::start(bed)-1L)
  j>0L & pos<IRanges::end(bed)[pmax(1L,j)]
}
active_midpoints <- function(pos,bed) {
  active <- (inside_peak(pos,bed$ac) | inside_peak(pos,bed$k4) |
              inside_peak(pos,bed$atac)) & !inside_peak(pos,bed$me3)
  site <- pos[active]
  code <- integer(length(site))
  for (j in 3:1) code[inside_peak(site,bed[[overlay_names[j+1L]]])] <- j
  c(length(pos),tabulate(code+1L,nbins=4L))
}

# 26k.3  Filter, collapse, count and retain all denominators ----
# The input for one chromosome is ordered by start and span. Collapse
# only within a selected route. Distinct endpoints that have the same
# midpoint and class still contribute separate votes.
for (i in seq_len(nrow(libraries))) {
  sample <- libraries[i]
  cat(format(Sys.time()),sample$library,"\n")
  local <- sample$input=="lab_bam"
  if (local) {
    f <- as.data.table(read_parquet(file.path(pairs,paste0(sample$library,".parquet"))))
    setorder(f,ch,left,span)
    versions <- c("half","read1","full")
    if (any(f$span>=65535L | f$span<=0L)) stop("Review span eligibility for ",sample$library)
  } else {
    f <- library_fragments(sample,work,pair_dir="")
    versions <- "common"
  }
  stopifnot(all(f$ch %in% 1:19))
  blocks <- split(seq_len(nrow(f)),f$ch)
  digits <- matrix(0L,nrow(territory),length(versions),dimnames=list(NULL,versions))
  depth <- exact <- list()
  for (j in seq_along(mouse_autosomes)) {
    chr <- mouse_autosomes[j]
    d <- f[blocks[[as.character(j)]]]
    permitted <- d$mapq>=30L
    if (local) {
      read1 <- d$q1>=30L
      eligible <- list(half=read1 & d$tlen_pos==1L,read1=read1,full=permitted)
    } else eligible <- list(common=permitted)
    for (version in versions) {
      keep <- which(eligible[[version]])
      first <- c(TRUE,diff(d$left[keep])!=0L | diff(d$span[keep])!=0L)
      selected <- keep[first]
      midpoint <- d$left[selected]+d$span[selected]%/%2L
      cell <- index[[j]][midpoint%/%50L+1L]
      if (anyNA(cell)) {
        print(d[selected[which(is.na(cell))[1L]]])
        stop("Midpoint beyond the autosome")
      }
      digits[,version] <- digits[,version]+tabulate(cell,nbins=nrow(territory))
      valid <- readable[cell]
      label <- paste(chr,version)
      exact[[label]] <- as.data.table(as.list(setNames(active_midpoints(midpoint[valid],intervals[[chr]]),
                                           c("ex_tot","ex_none","ex_up","ex_down","ex_invariant"))))
      depth[[label]] <- data.table(chrom=chr,route=version,
        n_all=if (version=="half") sum(d$tlen_pos==1L) else nrow(d),
        n_q30=length(keep),n_unique=length(selected),readable=sum(territory$cls[cell]>0L),
        without_gap=sum(valid),first_midpoint=midpoint[1L],first_cell=cell[1L])
    }
  }
  evidence <- cbind(rbindlist(depth),rbindlist(exact))
  totals <- evidence[,lapply(.SD,sum),by=route,.SDcols=c("n_all","n_q30","n_unique","readable",
                       "without_gap","ex_tot","ex_none","ex_up","ex_down","ex_invariant")]
  stopifnot(all(totals$n_unique==colSums(digits)),all(totals$without_gap==totals$ex_tot),
            all(totals$readable==colSums(digits[territory$cls>0L,,drop=FALSE])))
  print(totals[,.(route,n_unique,readable,without_gap,ex_up,ex_none)])
  saveRDS(list(library=sample,depth=evidence,totals=totals,counts=digits),
          file.path(out,paste0(sample$library,".rds")))
  rm(f,d,blocks,digits)
  gc(verbose=FALSE)
}
cat("Saved fragment counts in",out,"\n")
