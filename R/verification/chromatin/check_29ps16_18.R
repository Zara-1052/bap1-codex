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
out <- "29_position/tables/reference"
replay <- Sys.getenv("BAP1_POSITION_MASK")
prefix <- "first_collection_"
samples <- new("available.tsv")
old_sample <- old("mask_subset_sources.tsv")
stopifnot(identical(sort(samples[mapped==TRUE,run]),sort(old_sample$run)),
        identical(sort(samples[available_subset==TRUE,run]),sort(old_sample[complete_pairs==TRUE,run])))
missing <- samples[mapped==FALSE]
print(missing)
stopifnot(nrow(missing)==3L,all(missing$stage=="P12"))
counts <- new("blocks_and_sides.tsv.gz",chars="key")
genes <- record(replay,"block_count.tsv.gz")
arms <- record(replay,"flank_count.tsv.gz",chars="key")
labels <- as.vector(outer(old_sample$run,c("hard","full"),paste,sep="_"))
x <- counts[panel=="block"]
x[,block:=as.integer(key)]
fields <- c("block","chrom","bp",labels)
compare_tables("29ps16_blocks",x[,..fields],genes[,..fields],"block")
fields <- c("chrom","key","panel","region","bp",labels)
compare_tables("29ps16_sides",counts[panel!="block",..fields],arms[,..fields],c("key","panel","region"))
ratios <- new(paste0(prefix,"adult_checks.tsv"))
stopifnot(nrow(ratios)==98L,max(abs(ratios$prior-ratios$recount))<1e-8)
cat(nrow(ratios),"ratios recovered from original adult comparisons\n")
# Cross-check the physiological subset against 29v20 in the
# historical study, using the same 12 library IDs. This does
# not constitute a 16-sample reference check.
old_sub <- old("mask_subset_effects.tsv")[region!="center" & measurement=="share" &
    driver=="usual" & depth=="recorded" & reference %in% c("hard","full","full_minus_hard")]
effects <- new(paste0(prefix,"mask_shares_effects.tsv"))
main <- effects[region!="gene" & scheme=="complete" & subset=="all" & method %in% c("hard","full","full_minus_hard")]
terms <- c("estimate","variance","df","low","high","chr_low","chr_high","unpaired_low","unpaired_high","first","second")
keys <- c("region","age","method")
old_sub[,method:=reference]
keep <- c(keys,terms)
compare_tables("29ps17_measured",main[,..keep],old_sub[,..keep],keys,terms,2e-9,1e-10)
# All 13 paired mappings counted independently. Only 12
# enter the reduced comparison because one control lacks
# a measured partner. Predefine 2e-9 for the fitted quantities
# and 1e-10 relative for the chromosome sums.
key <- c("region","scheme","subset")
for (field in c("support.tsv","libraries.tsv.gz","effects.tsv")) {
  name <- paste0("mask_shares_",field)
  x <- new(paste0(prefix,name))
  y <- record(replay,name)
  keys <- if (field=="support.tsv") key else c(key,"method","age",if (field=="libraries.tsv.gz") "sample")
  continuous <- setdiff(names(y)[vapply(y,is.numeric,TRUE)],c("pairs","n_loci","chromosomes"))
  thresholds <- intersect(continuous,c("estimate","low","high","chr_low","chr_high","unpaired_low","unpaired_high"))
  compare_tables(paste0("29ps18_",sub("[.].*","",field)),x,y,keys,continuous,2e-9,1e-10,
      thresholds=setNames(rep(list(0),length(thresholds)),thresholds))
}
p <- new(paste0(prefix,"empty_probabilities.tsv"))
stopifnot(max(abs(p$probability-p$hypergeometric))<2e-9)
cat(nrow(p),"hypergeometric probabilities checked, largest discrepancy",max(abs(p$probability-p$hypergeometric)),"\n")
