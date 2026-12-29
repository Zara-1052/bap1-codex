source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
source("verification/chromatin/compare_29s.R")
r <- Sys.getenv("BAP1_SIDE_DNA")
key <- c("landmark","region","side")
sample <- new("side_dna_samples.tsv")
compare_tables("29s09_samples",sample,old("side_dna_samples.tsv"),"sample_id")
runs <- new("variant_runs.tsv")
source <- record("../investigations/variant/results","bam_metadata.tsv")
compare_tables("29s09_runs",runs,source[track %in% runs$track,.(track,condition,flowcell_lane)],"track")
x <- new("side_dna_values.tsv.gz")
y <- record(r,"side_dna_values.tsv.gz")
# A binary64 prefix ordered as in the reference should recover each
# field before decimal formatting to within one text-decoding ulp.
compare_tables("29s09_unrounded",x,y,key,names(y)[8:49],atol=1e-13,rtol=1e-15)
compare_tables("29s09_printed",new("side_dna_values_8g.tsv.gz"),old("side_dna_values.tsv.gz"),key)
check <- new("common_cg_checks.tsv")
cat("Independent common-CpG sums",sum(check$n),"maximum residual",max(check$max_error),"\n")
base <- c("group","assign","where","match","frac")
keys <- c(base,"base","min_cg")
side_check("29s10_dna","side_dna_effects.tsv.gz",c(keys,"scope"),
   c("n","n_before","n_pools_per_gt"),c("estimate","low","high","unpaired_low","unpaired_high"))
side_check("29s10_pools","side_dna_libraries.tsv.gz",c(keys,"sample"),c("n","n_before"),"contrast")
side_check("29s10_z","side_variant_effects.tsv",c(base,"measure","run"),
   c("n_control","n_mutant"),c("effect","low","high"))
side_check("29s10_z_tracks","side_variant_libraries.tsv.gz",c(base,"measure","sample"),signs="contrast")

