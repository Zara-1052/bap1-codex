# 29_chromhmm/section_29ch01_states.R
# Which genomic intervals do the four laboratory state names describe?
# Unit    one exported ChromHMM segment on the 200 bp mm10 grid
# Inputs  four 251230 BEDs, genomic sizes, 18 heatmap headers and archived lab file copies
# Outputs state registry, segment coordinates and copies, heatmap and library keys
# From research/R in mariner_env run
# Rscript 29_chromhmm/section_29ch01_states.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_chromhmm/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
plots <- "/data/rs_256/genomewide_plots"
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
project <- "/data2/rs_256/hic/cool/mariner_hi-c"
roots <- c(plots,file.path(project,"peaks"),file.path(repos,c("mariner_hi-c/peaks","loop-class/heatmaps")))
metadata <- "24_scale/tables/p99_other_marks.tsv"
historical <- "24_scale/tables/historical/p99_other_marks.tsv"
states <- c(S2="S2_facultative_heterochromatin",S3="S3_bivalent",
            S12="S12_active_enhancer",S14="S14_active_promoter(file_says_12)")
chromosomes <- c(paste0("chr",1:19),"chrX")
grid_bp <- 200L
sizes <- fread(file.path(project,"peaks/mm10.chrom.sizes"),header=FALSE,col.names=c("chrom","bp"))
sizes <- sizes[match(chromosomes,chrom)]
sizes[,bins:=bp%/%grid_bp+1L]
stopifnot(!anyNA(sizes),all(sizes$bins==ceiling(sizes$bp/grid_bp)))
write_precise(sizes,file.path(out,"chromosomes.tsv"))

# 29ch01.1  Trust the embedded state number over the file name ----
# The file ending in activepromoter has the number 12 in its name,
# but every segment in it is labeled 14. Keep excluded contigs
# because the original heatmaps include them.
paths <- Sys.glob(file.path(plots,"251230-Challana-*.bed"))
all_segments <- list()
for (path in paths) {
  x <- fread(path,header=FALSE,select=c(1:4,9),col.names=c("chrom","start","end","number","color"))
  stopifnot(uniqueN(x$number)==1L,uniqueN(x$color)==1L)
  id <- paste0("S",x$number[1L])
  x[,c("row","id","state","file"):=list(.I,id,states[[id]],basename(path))]
  x[,c("main","autosomal"):=list(chrom %in% chromosomes,chrom %in% chromosomes[1:19])]
  x[,mid:=(start+end)%/%2L]
  invalid <- x[start<0 | end<=start | start%%grid_bp!=0L | end%%grid_bp!=0L]
  if (nrow(invalid)) {
    print(head(invalid))
    stop("Check state endpoints in ",path)
  }
  all_segments[[id]] <- x
}
stopifnot(setequal(names(all_segments),names(states)))
segments <- rbindlist(all_segments[names(states)])
print(segments[,.(total=.N,main=sum(main),autosomes=sum(autosomal),label=unique(number),color=unique(color)),by=file])
print(head(segments[main==FALSE]))
write_precise(segments,file.path(out,"state_segments.tsv.gz"))

# 29ch01.2  Check copies and the amount of shared territory ----
# The genomic denominator includes autosomes and X, with one final
# partial bin per chromosome. No segment from another state may
# occupy the same bin. A chromosome can contain adjacent segments.
files <- c(unlist(lapply(roots,function(d) Sys.glob(file.path(d,"251230-Challana-*.bed")))),
           file.path(repos,"emseq-repo/data/chromatin/bivalent.bed"))
copies <- data.table(path=files,bytes=file.size(files),date=as.character(as.Date(file.mtime(files),tz="UTC")),
                      md5=unname(tools::md5sum(files)))
print(copies[,.(n=.N,first=min(date),latest=max(date)),by=md5])
write_precise(copies,file.path(out,"copies.tsv"))
kept <- segments[main==TRUE]
ordered <- kept[order(chrom,start,end)]
ordered[,previous_end:=shift(cummax(end)),by=chrom]
if (any(ordered$start<ordered$previous_end,na.rm=TRUE)) {
  print(head(ordered[start<previous_end]))
  stop("A 200 bp position was assigned to more than one segment")
}
state_info <- segments[,.(file=unique(file),label_in_file=unique(number),segments_all=.N,
    segments_chr1_19X=sum(main),bins=sum((end[main]-start[main])%/%grid_bp),
    bp=sum(end[main]-start[main])),by=state]
state_info[,genome_fraction:=bins/sum(sizes$bins)]
print(state_info)
write_precise(state_info,file.path(out,"state_summary.tsv"))
write_precise(segments[,.N,by=chrom],file.path(out,"contigs.tsv"))

# 29ch01.3  Recover library labels from the deepTools headers ----
# One state can appear in more than one matrix version. Resolve
# the state from its first BED row and check every row in section 02.
matrix_paths <- Sys.glob(file.path(plots,"*/matrix_*state*.gz"))
track <- fread(metadata,colClasses=list(character="date"))
earlier <- fread(historical,colClasses=list(character="date"))
read_header <- function(path) {
  handle <- gzfile(path,"rt")
  on.exit(close(handle))
  lines <- readLines(handle,n=2L)
  header <- jsonlite::fromJSON(substring(lines[1L],2L))
  first <- strsplit(lines[2L],"\t",fixed=TRUE)[[1L]]
  id <- paste0("S",first[4L])
  stopifnot(header$group_boundaries[2]==nrow(all_segments[[id]]),
     all(header$upstream==5000L),all(header$downstream==5000L),all(header[["bin size"]]==10L),
     all(diff(header$sample_boundaries)==1000L),all(header[["ref point"]]=="center"))
  labels <- header$sample_labels
  sample <- track[match(paste0(labels,".bw"),track)]
  old <- earlier[match(paste0(labels,".bw"),track)]
  stopifnot(!anyNA(sample$public_name),!anyNA(old$public_name),!anyDuplicated(labels))
  data.table(matrix=basename(path),path=path,id=id,rows=header$group_boundaries[2],
      upstream=header$upstream[1],bin_bp=header[["bin size"]][1],
      missing_zero=header[["missing data as zero"]],skip_zeros=header[["skip zeros"]],
      modified=as.character(as.Date(file.mtime(path),tz="UTC")),position=seq_along(labels),
      label=labels,mark=sample$mark,genotype=sample$genotype,date=sample$date,
      public_name=sample$public_name,old_name=old$public_name,old_date=old$date)
}
libraries <- rbindlist(lapply(matrix_paths,read_header))
matrices <- libraries[,.(id=unique(id),mark=unique(mark),rows=unique(rows),n=.N,first=label[1],
    upstream=unique(upstream),bin_bp=unique(bin_bp),modified=unique(modified),
    zero=unique(missing_zero),skip=unique(skip_zeros)),by=.(matrix,path)]
print(matrices[,.(matrix,id,rows,n,modified)])
print(libraries[date!=old_date,.(label,old_name,public_name,old_date,date)][!duplicated(label)])
write_precise(libraries,file.path(out,"matrix_libraries.tsv"))
write_precise(matrices,file.path(out,"matrices.tsv"))
cat("Saved the four region definitions and matrix versions in",out,"\n")
