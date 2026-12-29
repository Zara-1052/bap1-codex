source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_k36_context/tables"
scratch <- Sys.getenv("BAP1_CONTEXT_REPLAY")
records <- readRDS(file.path(out,"level_profiles.rds"))
series <- c("population","measurement","age")
peaks <- c(series,"chrom","start","end","landmark","id","block")
# Coordinates, tie masks and every full-sample rank must match.
# Allow 1e-10 for logs, correlations and deletion t intervals
# given independent arithmetic in R and the source.
compare_tables("29kc01_coordinates",new("k36_overlap_coordinates.tsv.gz"),
     old("k36_overlap_coordinates.tsv.gz"),peaks,c("k36","k27"),1e-10)
ranks <- records[,{
  stem <- paste(population[1L],measurement[1L],age[1L],sep="_")
  original <- readBin(file.path(scratch,paste0(stem,".rank")),numeric(),2L*.N+1L,endian="little")
  target <- as.numeric(rbind(rank(k36),rank(k27)))
  stopifnot(length(target)==length(original))
  list(observations=.N,different=sum(target!=original),worst=max(abs(target-original)))
},by=series]
write_precise(ranks,"verification/chromatin/29kc01_ranks.tsv")
print(ranks)
stopifnot(all(ranks$different==0))
values <- c("case_rate","other_rate","diff","diff_lo","diff_hi","rr","rr_lo","rr_hi",
     "fraction_events_captured","rho","rho_low","rho_high","expected","rho_equal_gene_weight")
compare_tables("29kc02_associations",new("k36_overlap_levels.tsv"),old("k36_overlap_levels.tsv"),
       series,values,1e-10,thresholds=list(rr_lo=1,rr_hi=1,rho_low=0,rho_high=0,diff_lo=0,diff_hi=0))

