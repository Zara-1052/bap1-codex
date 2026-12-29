# 24_consumers/section_24an_claim_locations.R
# Does a scale-sensitive statistic actually enter the cited result?
# Unit is a documented analysis use, backed by a file and line location.
# Inputs are 24al's original entries, the paper scripts and the research archive.
# Outputs include tables/resolved_lines.tsv and tables/search/ source references.
# Working directory is research/R
# Rscript 24_consumers/section_24an_claim_locations.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("shared/decimal_input.R")
out <- "24_consumers/tables"
search <- file.path(out,"search")
dir.create(search,showWarnings=FALSE)
cool <- "/data2/rs_256/hic/cool"
paper <- file.path(cool,"paper")
early <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"early-modality")
research <- normalizePath("..")
locations <- as.data.table(tsv_decimal(file.path(out,"reader_lines.tsv")))
uses <- fread(file.path(out,"consumers.tsv"))

# 24an.1  Check each cited line against the later archived version ----
# Two scripts in earlier paper folders were retired on December 20.
# The corresponding operations still exist in the adjacent analysis tree.
# These copies establish the statement but not the old files' byte identity.
locations[,current:=file]
locations[id=="C26",current:=file.path(cool,"cooltools/mark_saddle/dev_comparison/scripts/loop_polycomb_analysis.py")]
locations[id=="C31",current:=file.path(cool,"exploratory/megaenhancer_report/scripts/38_loop_to_trans_match.py")]
locations[,current_line:=line]
locations[id %in% c("C29","C35","C36"),current_line:=line+1L]
locations[id=="C70",current_line:=69L]
locations[,matches_now:=vapply(seq_len(.N),function(i) {
  text <- readLines(current[i],warn=FALSE)
  current_line[i] %in% grep(match_text[i],text,fixed=TRUE)
},logical(1L))]
print(locations[found==FALSE,.(id,line,current_line,match_text,matches_now)])
if (any(!locations$matches_now)) print(locations[matches_now==FALSE])
write_precise(locations,file.path(out,"resolved_lines.tsv"))
print(uses[, .N,by=classification])

# 24an.2  Locate uses of the old TAD signal columns ----
# The archived compute notebook marks its correlation table as a legacy
# product. A change in one of these numbers need not affect a figure.
pattern <- "TAD_signal_modifications|spannorm|_span_delta|_anchor_delta|f1_correlations|f1_tad_pc1"
readers <- system2("grep",c("-rIlE",shQuote(pattern),shQuote(paper)),stdout=TRUE)
writeLines(readers,file.path(search,"tad_readers.txt"))
specific <- system2("grep",c("-rInE",shQuote("_span_delta|_anchor_delta|f1_correlations"),shQuote(paper)),stdout=TRUE)
specific <- specific[!grepl("fig1_compartment_tad[.]py|reference/tads/tad_signal[.]py",specific)]
writeLines(substr(specific,1L,300L),file.path(search,"tad_columns.txt"))
fig1 <- file.path(paper,"Figure1_domain_remodeling")
print(grep("legacy tables|aren't used",readLines(file.path(fig1,"Figure1_compute.ipynb")),value=TRUE))
cat("Current f1_correlations files",sum(grepl("f1_correlations",list.files(file.path(fig1,"results")))),"\n")

# 24an.3  Inspect the escaper text separately from peak signs ----
# Remove markup before finding marker mentions. Preserve source path and
# character position to distinguish the two versions of the walkthrough.
html <- reticulate::import("html",convert=TRUE)
files <- file.path(early,c("html/escaper_go_walkthrough.html","escaper_go_walkthrough.html","docs/histones-cpgs.md"))
mentions <- rbindlist(lapply(files,function(path) {
  x <- paste(readLines(path,warn=FALSE),collapse="\n")
  x <- gsub("(?s)<script.*?</script>|<style.*?</style>","",x,perl=TRUE)
  text <- gsub("[[:space:]]+"," ",html$unescape(gsub("<[^>]+>"," ",x,perl=TRUE)))
  at <- gregexpr("H2AK119ub|K119ub|H3K36me3|MeCP2",text,perl=TRUE)[[1L]]
  if (at[1L]<0L) return(NULL)
  data.table(file=path,position=as.integer(at),context=substring(text,pmax(at-160L,1L),at+159L))
}))
write_precise(mentions,file.path(search,"escaper_mentions.tsv"))
print(mentions[, .N,by=file])
script <- readLines(file.path(early,"viz_sections/section_96_escaper_histone_vs_rna.R"))
print(script[grep("marks_to_plot <-",script,fixed=TRUE)+0:2])

# 24an.4  Distinguish 500 bp window counts from the matched support ----
documents <- file.path(research,c("FINDINGS.md","investigations/regulatory_dna/geography.md",
                                  "README.md","OPUS_REPORT.md"))
references <- rbindlist(lapply(documents,function(file) {
  text <- readLines(file,warn=FALSE)
  i <- grep("0[.]406|822 KR",text)
  if (!length(i)) return(NULL)
  data.table(file=file,line=i,text=substr(text[i],1L,220L))
}))
write_precise(references,file.path(search,"ub_statements.tsv"))
print(references[,.(file,line)])
# Look for potential direct readers of the old anchor-span table,
# excluding this review and all translation files.
top <- list.files(research,full.names=TRUE,all.files=TRUE,no..=TRUE)
top <- top[!basename(top) %in% c("R",".git")]
anchor <- system2("grep",c("-rIl","--exclude-dir=offset_consumers","anchor_span_signal",shQuote(top)),stdout=TRUE)
writeLines(anchor,file.path(search,"anchor_readers.txt"))
cat("Saved source references in",search,"\n")

