# 97_explanations/section_97ex01_tissue_and_strands.R
# How many independent adult measurements underlie agreement across the DNA assays?
# Unit    One mouse in an adult pool, then one CpG × pool × count field.
# Inputs  01a and 01f donor records, 56a target grid, 57a EM library key,
#         58a and 58c evoC counts, 58d fits, 58f QR coefficients and 90n labels.
# Outputs 97_explanations/tables/{adult_contributors,adult_pairs,library_sums,
#         fit_pairs,control_markers}.tsv.
# From research/R in mariner_env run   Rscript 97_explanations/section_97ex01_tissue_and_strands.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_explanations/tables"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
dna <- "01_measurements/tables"
evoc <- "58_evoc/tables"
mouse <- read.delim(file.path(dna,"adult_evoC.tsv"))
libraries <- read.delim(file.path(dna,"evoc_samples.tsv"))
donors <- read.delim(file.path(dna,"deep_EM_evoC.tsv"))
em <- read.delim("57_em/tables/export.tsv")
labels <- read.delim("90_genotype/tables/label_evidence.tsv")
example_pair <- "M1"

# 1. Follow a mouse into its two adult libraries. A paired comparison
# uses the same sex and batch in controls and mutants. The pilot ID
# names a third assay on a single mouse, including a subset of these tags.
mouse_fields <- c("tag","sex","condition","batch","sample","pilot")
lost <- anti_join(mouse,donors,by=mouse_fields)
extra <- anti_join(donors,mouse,by=mouse_fields)
if (nrow(lost)+nrow(extra)) {
  print(list(lost=lost,extra=extra))
  stop("Adult donor assignments differ")
}
stopifnot(!anyDuplicated(mouse$tag),!anyDuplicated(donors$tag))
contributors <- donors %>% transmute(tag,condition,sex,batch,pair=paste0(sex,batch),
     evoC=sample,EM=em_sample,library,pilot) %>% arrange(pair,condition,tag)
print(filter(contributors,pair==example_pair))
by_pool <- contributors %>% group_by(pair,sex,batch,condition,evoC,EM,library) %>%
  summarise(mice=n_distinct(tag),tags=paste(tag,collapse=","),pilots=sum(!is.na(pilot)),.groups="drop")
stopifnot(!anyDuplicated(by_pool$evoC),!anyDuplicated(by_pool$EM),all(table(by_pool$pair,by_pool$condition)==1))
write_precise(contributors,file.path(out,"adult_contributors.tsv"))
write_precise(by_pool,file.path(out,"adult_pairs.tsv"))

# 2. Cre status and retention of Bap1 are distinct questions. Retain the recorded genotypes
# explicitly. The donor linkage tests the records, not tube contents.
print(xtabs(~ stage + condition + genotype,libraries))
controls <- labels %>% filter(label=="control") %>%
   dplyr::select(assay,stage,library,cre_marker,intact,flag,call) %>%
   mutate(has_marker_measurement=!is.na(cre_marker) & nzchar(cre_marker))
print(xtabs(~ assay + has_marker_measurement,controls))
print(filter(controls,flag))
write_precise(controls,file.path(out,"control_markers.tsv"))
roster <- unique(em[c("sample","evoC","source_tag_ids","genotype","sex","batch")])
i <- match(by_pool$EM,roster$sample)
tags <- vapply(strsplit(roster$source_tag_ids[i],",",fixed=TRUE),
               function(x) paste(sort(as.integer(x)),collapse=","),"")
adult <- subset(libraries,stage=="adult")
stopifnot(!anyNA(i),!anyDuplicated(roster$sample),setequal(roster$sample,by_pool$EM),
   setequal(adult$sample_id,by_pool$evoC),all(tags==by_pool$tags),all(roster$evoC[i]==by_pool$evoC),
   all(roster$sex[i]==by_pool$sex),all(roster$batch[i]==by_pool$batch),
   all(roster$genotype[i]==by_pool$condition))
cat(nrow(contributors),"distinct adult donors,",nrow(by_pool),"pools and",sum(by_pool$pilots),"pilot tags\n")

# 3. The requested genomic CpG coordinates refer to the first C
# on the forward strand, in one-based notation. Adding the two sides
# must recover the old dyad counts, including unclassified calls.
request <- read.delim("56_direction/tables/sites.tsv.gz")
positions <- read.delim("58_evoc/request/sites.tsv.gz")
dyads <- readRDS("58_evoc/request/merged.rds")
strands <- readRDS(file.path(evoc,"strands.rds"))
stopifnot(identical(positions,request),!anyDuplicated(positions),nrow(positions)==dim(strands)[1],
    identical(dimnames(strands)[[2]],c("plus","minus")),
    identical(dimnames(strands)[[3]],dimnames(dyads)[[3]]),
    setequal(libraries$sample_id,dimnames(dyads)[[2]]),setequal(libraries$sample_id,dimnames(strands)[[4]]))
id <- by_pool$evoC[1]
print(positions[1,])
print(rbind(strands[1,,,id],merged=dyads[1,id,]))
reconcile <- function(id) {
  observed <- strands[,"plus",,id]+strands[,"minus",,id]
  previous <- dyads[,id,]
  wrong <- which(observed!=previous,arr.ind=TRUE)
  if (nrow(wrong)) {
    j <- wrong[1,1]
    print(list(id=id,position=positions[j,],sums=observed[j,],merged=previous[j,]))
    stop("Unreconciled count")
  }
  data.frame(sample=id,field=colnames(observed),sites=nrow(observed),
             strand_sums=colSums(observed),merged_sums=colSums(previous))
}
totals <- bind_rows(lapply(libraries$sample_id,reconcile))
write_precise(totals,file.path(out,"library_sums.tsv"))
cat(sum(totals$sites),"count cells. Summing cannot detect a strand swap.\n")

# 4. Which calculations were actually repeated? The second route used
# the workbook and the original strand ZIP. Match by the held-out
# library, selection, coverage rule and chemical outcome before counting.
qr <- read.delim(file.path(evoc,"independent_fits.tsv"))
pools <- read.delim(file.path(evoc,"measurements.tsv.gz"))
key <- c("sample","group","screen","sex","rule","field")
candidates <- semi_join(pools,qr,by=key)
stopifnot(!anyDuplicated(qr[key]),!anyDuplicated(candidates[key]))
fit_pairs <- qr %>% dplyr::select(all_of(key),age,genotype,available,qr=A) %>%
  left_join(candidates %>% dplyr::select(all_of(key),observations=available,equations=A),by=key)
stopifnot(!anyNA(fit_pairs),all(fit_pairs$observations==fit_pairs$available))
print(xtabs(~ rule + field,fit_pairs))
write_precise(fit_pairs,file.path(out,"fit_pairs.tsv"))
cat(nrow(fit_pairs),"paired estimates, including repeated use of each pool. Saved tables in",out,"\n")
