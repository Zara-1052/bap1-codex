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
out <- "29_coding/tables"
# Every gene and sample key, label and omission count is exact.
# Decimal weights and IRLS roundoff affect ULPs on near-zero
# rates. Allow 2e-9 in the log ratios and 2e-8 in percentage points,
# and keep interval crossings at zero exact.
fields <- c("mode","driver","area","match","baseline","subset","zero","outcome")
for (type in c("summary","genes","samples")) {
  file <- paste0("within_contribution_initial_",type,if (type=="summary") ".tsv" else ".tsv.gz")
  a <- new(file)
  b <- old(file)
  keys <- c(fields,switch(type,summary="metric",genes="id",samples=c("control","mutant")))
  continuous <- switch(type,summary=c("initial_mass","estimate","chr_lo","chr_hi","sample_min","sample_max"),
     genes=c("contribution_within","contribution_amount","gene_fraction_pp"),
     samples=c("total","within","amount","fixed_fraction","unweighted_fraction"))
  compare_tables(paste0("29c23_",type),a,b,keys,continuous,atol=2e-8,
           thresholds=list(estimate=0,chr_lo=0,chr_hi=0))
  extended <- new("extension",sub("initial","all",file))
  common <- extended[match %in% a$match]
  compare_tables(paste0("29c23_extra_",type),common,a,keys,continuous,atol=2e-8,
          thresholds=list(estimate=0,chr_lo=0,chr_hi=0))
  cat("Additional",type,nrow(extended)-nrow(common),"\n")
}
x <- new("within_influence_genes.tsv")
y <- old("within_influence_genes.tsv")
continuous <- setdiff(names(x)[vapply(x,is.double,TRUE)],c("n_high","n_low","all_blocks","blocks_any","adult_rank","interaction_rank"))
compare_tables("29c24_genes",x,y,"id",continuous,atol=2e-9,rtol=5e-12,thresholds=list(adult_deletion=0,interaction_deletion=0))
x <- new("within_influence_components.tsv.gz")
y <- old("within_influence_components.tsv.gz")
keys <- c("id","mark","arm")
compare_tables("29c24_components",x,y,keys,setdiff(names(x),keys),atol=2e-12)
x <- new("within_influence_effects.tsv")
y <- old("within_influence_effects.tsv")
keys <- c("feature","test","outcome")
compare_tables("29c25_effects",x,y,keys,setdiff(names(x),c(keys,"n","evaluation","n_chrom")),atol=2e-9,
            thresholds=list(low=0,high=0,chr_low=0,chr_high=0))
