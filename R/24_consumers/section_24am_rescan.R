# 24_consumers/section_24am_rescan.R
# Which additional uses or thresholds can be found in the current tree?
# Unit is a screened source file, with line numbers for direct references.
# Inputs are the unmodified research archive, three repositories, the
# Hi-C paper scripts and the five original screening lists.
# Outputs are tables/search/ fresh lists, line references and differences.
# Working directory is research/R
# Rscript 24_consumers/section_24am_rescan.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("24_consumers/readers.R")
out <- "24_consumers/tables/search"
dir.create(out,showWarnings=FALSE)
base <- "/data2/codex"
paper <- "/data2/rs_256/hic/cool/paper"
research <- file.path(base,"research")
repos <- file.path(base,"repos",c("early-modality","mariner_hi-c","emseq-repo"))
saved <- file.path(research,"reviews/opus_audit/offset_consumers/results/search")
areas <- list.files(research,full.names=TRUE,all.files=TRUE,no..=TRUE)
areas <- areas[!basename(areas) %in% c("R",".git")]
extensions <- c("py","R","r","Rmd","sh","sb","smk","ipynb")

# 24am.1  Re-run keyword searches with the unmodified source folders ----
# Save locations separately from document contents. This allows source
# inspection without duplicating sequences or large result files.
search_files <- function(paths,expression,extensions,lines=FALSE) {
  paths <- paths[dir.exists(paths) | tools::file_ext(paths) %in% extensions]
  options <- paste0("--include='*.",extensions,"'")
  command <- paste("grep",if (lines) "-rInE" else "-rIlE","--exclude-dir=.git",
                   paste(options,collapse=" "),shQuote(expression),paste(shQuote(paths),collapse=" "))
  if (lines) command <- paste(command,"| cut -d: -f1,2")
  text <- system(command,intern=TRUE)
  if (!is.null(attr(text,"status")) && attr(text,"status")>1) stop("Check search locations")
  text
}
relative <- function(paths) sub("^/data2/codex/","",paths)
generic <- paste0("pyBigWig|rtracklayer|import[.]bw|BigWigFile|bigWigAverageOverBed|computeMatrix|",
       "multiBigwigSummary|bamCompare|bigwigCompare|bwtool|rnorm|_norm[.]bw|genomewide_plots|chromatin_tracks")
explicit <- paste0("genomewide_plots|rnorm|media/rs_256/normalization|chromatin_tracks|early-tp/|",
       "sdsc/bigwigs|peaks/bws|bws/|H2AK119ubCtrl|H3K27acCtrl|ATACctrl|H3K27me3[cC]trl|",
       "MeCP2Ctrl|H3K4me3Ctrl|H3K27me1Ctrl|H3K36me3Ctrl|260204_ap_bap1|H2Az_early|_norm[.]bw")
candidates <- relative(search_files(c(areas,repos),generic,extensions))
hits <- relative(search_files(c(areas,repos),explicit,c(extensions,"yaml","yml","tsv","json"),TRUE))
hits <- hits[!grepl("/ALLCools/|^research/manifests/chromatin_tracks[.]tsv",hits)]
links <- gzfile(file.path(out,"path_refs.txt.gz"),open="wt")
writeLines(hits,links)
close(links)
repo <- sort(unique(c(candidates[startsWith(candidates,"repos/") & !grepl("ALLCools",candidates)],
                    sub(":[0-9]+$","",hits[startsWith(hits,"repos/")]))),method="radix")
cat("Direct file references",length(hits),"in",length(repo),"repository candidates\n")

# 24am.2  Include indirect calls and mark-derived thresholds ----
core <- paste0('from measure import|import measure|get_signal[(]|retained/regions|regions/tiles|BASE/"tiles"|',
               'fetch[(]|track_order[(]|tracks[(][)]|chromatin_tracks|[.]h5"')
marks <- "(ub|ac|me3|atac|ring|gst|k36me2|k36me3|z|zac|zub|ctcf|k4|k27me1)"
columns <- paste0("(adult|P12|P13|early)_",marks,"_(ctrl|mut)|mark *== *[\"']",marks,
                  "|[.]mark|\\[.mark.\\]|track_order|tracks[(][)]")
research_users <- function(pattern) {
  x <- relative(search_files(areas,pattern,c("py","R")))
  sort(sub("^research/","./",x[!startsWith(x,"research/code/core")]),method="radix")
}
core_users <- research_users(core)
column_users <- research_users(columns)
rule <- paste0("(ub|k36me2|k36me3|z|zub|zac|gst|ring|me3|ac|k27|me1|atac|k4)(12)?_d\\b *(>=|<=|>|<)",
               "|_d[.]values *(>=|<=|>|<)|_d[.](gt|lt|ge|le)[(]")
thresholds <- search_files(file.path(research,"investigations"),rule,"py",TRUE)
writeLines(thresholds[!grepl("/earlier/",thresholds)],file.path(out,"thresholds.txt"))
hic <- search_files(paper,paste0("pyBigWig|rtracklayer|import[.]bw|bigWigAverageOverBed|computeMatrix|",
                    "multiBigwigSummary|bwtool|rnorm|genomewide_plots|[.]bw"),c("py","R","r","ipynb","sh","sb"))
hic <- sub(paper,".",hic,fixed=TRUE)

# 24am.3  Keep the historical and current file lists distinct ----
# The original scan predates subsequent changes. A missing string in
# the current paper tree alone cannot refute an earlier observation.
lists <- list(astra_core_consumers=core_users,candidate_files=candidates,hic_paper_candidates=hic,
              repo_candidates=repo,track_column_users=column_users)
changes <- list()
for (name in names(lists)) {
  old <- readLines(file.path(saved,paste0(name,".txt")))
  now <- lists[[name]]
  writeLines(now,file.path(out,paste0(name,".txt")))
  all_files <- union(old,now)
  changes[[name]] <- data.table(search=name,file=all_files,before=all_files %in% old,now=all_files %in% now)
}
counts <- rbindlist(changes)
print(counts[,.(archived=sum(before),recovered=sum(before & now),added=sum(!before & now),
               absent=sum(before & !now)),by=search])
write_precise(counts,file.path(out,"coverage.tsv"))
studies <- fread("24_consumers/tables/consumers.tsv")
current <- classify_files(screened_paths(lists),studies$file)
write_precise(current,file.path(out,"dispositions.tsv"))
print(current[, .N,by=disposition])
cat("Saved current search comparisons in",out,"\n")

