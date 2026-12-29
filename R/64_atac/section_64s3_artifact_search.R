# 64_atac/section_64s3_artifact_search.R
# Which candidate plot and interval files were recoverable in the laboratory directories?
# Unit    One eligible local file, with the search limits kept visible.
# Inputs  Specified DPA, peak, reference workbook and genome-wide plot directories.
# Outputs 64_atac/tables/{plot_candidates,size_candidates,near_rows,atac_beds,report_copies,
#         writer_names}.tsv.
# From research/R in mariner_env run   Rscript 64_atac/section_64s3_artifact_search.R

source("shared/precision.R")
folder <- "64_atac/tables"
lab <- Sys.getenv("LAB_2","/data2/rs_256")
plots <- Sys.getenv("ATAC_PLOT_INPUTS","/data/rs_256/genomewide_plots")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
work <- file.path(lab,"workdir")
dpa <- file.path(work,"DPA")
functional <- file.path(work,"Func_annotation_v2")
peaks <- file.path(lab,"hic/cool/mariner_hi-c/peaks")
paper <- file.path(lab,"hic/cool/paper")
tables <- file.path(lab,"hic/cool/cooltools/mark_saddle/diffbind_rep")
data.table::setDTthreads(1L)

# 1. The original plot-name search also matched MATH1. Keep every
# match and flag the actual volcano and MA plot names separately.
local_files <- function(folders,depth) {
  stopifnot(all(dir.exists(folders)))
  x <- system2("find",c(shQuote(folders),"-maxdepth",depth,"-type","f"),stdout=TRUE)
  if (!is.null(attr(x,"status"))) stop("Search failed under ",folders[1])
  x[!startsWith(basename(x),"._")]
}
paths <- local_files(c(dpa,paper,peaks,tables,plots),6L)
name <- tolower(basename(paths))
candidate <- paths[grepl("atac.*(volcano|ma.*plot|_ma)",name)]
listings <- data.frame(file=candidate,actual=grepl("_(MA|volcano)_plot[.]",basename(candidate)))
print(table(listings$actual))
write_precise(listings,file.path(folder,"plot_candidates.tsv"))

# 2. Restrict the peak-list search to the same file sizes and
# depths. GNU find rounds up the number of storage units. Count
# literal newline characters since this is a file-identity test.
line_count <- function(path) {
  result <- system2("wc",c("-l",shQuote(path)),stdout=TRUE)
  if (!is.null(attr(result,"status"))) stop("Unreadable source ",path)
  as.integer(sub(" .*","",trimws(result)))
}
candidate_rows <- function(folders,depth,lower,unit,upper) {
  paths <- local_files(folders,depth)
  size <- file.size(paths)
  include <- ceiling(size/unit)>lower & ceiling(size/2^20)<upper
  file <- paths[include & !grepl("[.](png|svg|pdf|xlsx|gz|bw|bam|bai|rds|RData|bdg)$",paths)]
  data.frame(depth,file,lines=vapply(file,line_count,integer(1),USE.NAMES=FALSE))
}
candidates <- rbind(candidate_rows(c(work,peaks,plots),4L,1,2^20,20),
                    candidate_rows(c(dpa,functional,paper,tables),6L,500,2^10,30))
near <- subset(candidates,lines>=75860 & lines<=75870)
print(near)
write_precise(candidates,file.path(folder,"size_candidates.tsv"))
write_precise(near,file.path(folder,"near_rows.tsv"))

# 3. This first search misses the actual 78,674-row consensus.
# Recover larger neighboring BEDs before comparing them by coordinate
# in section 64e2. An exact copy of the annotated text is not
# evidence for which script generated the original.
beds <- list.files(file.path(peaks,"atac_seq"),pattern="[.]bed$",full.names=TRUE)
sizes <- data.frame(file=beds,lines=vapply(beds,line_count,integer(1),USE.NAMES=FALSE))
print(sizes)
write_precise(sizes,file.path(folder,"atac_beds.tsv"))
reports <- c(subset(read.delim(file.path(folder,"runs.tsv")),run=="full")$source,
             file.path(repos,"emseq-repo/data/diffbind/ATAC_diffbind.txt"))
copies <- data.frame(path=reports,md5=unname(tools::md5sum(reports)))
print(copies)
write_precise(copies,file.path(folder,"report_copies.tsv"))

# 4. Search the same two trees for the output stem. Record the
# related filenames in the three plausible DPA scripts explicitly.
stems <- system2("grep",c("-rln","summit_appended",shQuote(c(dpa,peaks))),stdout=TRUE)
if (isTRUE(attr(stems,"status")>1L)) stop("Could not examine output-name provenance")
stems <- stems[!grepl("/[.]_",stems)]
scripts <- list.files(dpa,pattern="^ap_ml_diffbind.*[.]R$",full.names=TRUE)
writers <- lapply(scripts,function(file) {
  text <- readLines(file)
  data.frame(file,explicit=sum(grepl("summit_appended",text,fixed=TRUE)),
         related=sum(grepl("_diffbind_results_ap.txt",text,fixed=TRUE)),total_matches=length(stems))
})
write_precise(do.call(rbind,writers),file.path(folder,"writer_names.tsv"))
if (length(stems)) print(head(stems,10))
cat("Saved file samples and search boundaries in",folder,"\n")
