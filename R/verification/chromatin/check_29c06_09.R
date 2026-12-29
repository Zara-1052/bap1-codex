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
# RNA estimates are refitted in chapter 10 with the same DESeq2
# release. Allow 1e-10 absolute and 1e-12 relative for iterative
# doubles and text conversion. Require exact IDs and eligibility.
r <- new("timing_candidates.tsv.gz")
y <- old("timing_genes.tsv.gz")
common <- intersect(names(r),names(y))
stopifnot(identical(r$landmark,y$landmark))
compare_tables("29c06_genes",r[,..common],y[,..common],"landmark",
        grep("^(log2_|padj_|se_|baseMean|pos)",common,value=TRUE),atol=1e-10,rtol=1e-12,
        thresholds=list(baseMean=100,log2_adult_genotype=0,log2_early_genotype=0,log2_genotype_age_interaction=0))
r <- new("promoter_eligibility.tsv.gz")
y <- old("gene_location_sites.tsv.gz")
common <- intersect(names(r),names(y))
compare_tables("29c07_promoters",r[,..common],y[,..common],"landmark")
r <- new("coding_genes.tsv.gz")
y <- old("coding_genes.tsv.gz")
stopifnot(identical(r$id,y$id))
estimated <- grep("(_lfc|_se|_q|baseMean|fraction|min_overlap|minimum_reciprocal10|Fold|FDR)$",names(r),value=TRUE)
compare_tables("29c07_roster",r,y,"id",estimated,atol=1e-10,rtol=1e-12,
   thresholds=list(early_lfc=0,adult_lfc=0,interaction_lfc=0,early_q=.05,adult_q=.05,interaction_q=.05,
                   baseMean=100,minimum_reciprocal10=.8,min_overlap=.8,Fold=0,FDR=.05))
for (label in c("all","support","parts","positions")) {
  filename <- paste0("me1_blocks_",label,if (label=="support") ".tsv" else ".tsv.gz")
  r <- new(filename)
  y <- old(filename)
  key <- switch(label,parts=c("block","start","end"),support=c("panel","area"),"block")
  stopifnot(all(vapply(key,function(k)all(r[[k]]==y[[k]]),TRUE)))
  # Same binary32 inputs aggregated as doubles in separate interval
  # orders. Allow 2e-10 signal units for cumulative-sum cancellation
  # in a 20 kb or wider interval. Direction uses its own exact check.
  real <- grep("^(GC|CG|unresolved|hidden|midpoint|adult_k36me2|k36me2_change)",names(y),value=TRUE)
  compare_tables(paste0("29c08_",label),r,y,key,real,atol=2e-10,thresholds=list(k36me2_change=0))
}
compare_tables("29c09_bams",new("bam_sources.tsv"),old("bam_sources.tsv"),"sample")
compare_tables("29c09_normal",new("parmar_libraries.tsv"),old("parmar_libraries.tsv"),"accession")
m <- new("libraries.tsv")
for (name in c("adult","early","me1","ac","normal","k4")) {
  data <- m[assay==name]
  y <- old(paste0("coding_",name,"_libraries.tsv"))
  fields <- intersect(names(data),names(y))
  compare_tables(paste0("29c09_",name),data[,..fields],y[,..fields],"key")
}
# Check every input receipt that identifies a retained public file.
for (i in which(!m$assay %in% c("ring","early","normal"))) {
  row <- m[i]
  if (row$assay=="adult") {
    f <- file.path(reference,paste0(row$key,"_aligned.json"))
  } else f <- file.path("../investigations/fragments/results",paste0(row$key,"_complete.json"))
  data <- jsonlite::fromJSON(f)
  sha <- if (row$assay=="adult") data$hash else data$sha256
  stopifnot(sha==row$sha256,data$autosomes==row$expected,data$label==row$label)
}
cat("All recorded samples, coordinates and library receipts agree.\n")
