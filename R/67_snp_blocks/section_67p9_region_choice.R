# 67_snp_blocks/section_67p9_region_choice.R
# Does the later 47.5 Mb estimate alter what can be said about RNA and H2AK119ub?
# Unit    A tested gene or tested adult H2AK119ub interval, assigned by midpoint.
# Inputs  67j2 RNA membership, 67j4 peak coordinates and 67o4 exclusions.
# Outputs 67_snp_blocks/regional/{region_results.tsv,region_masks.tsv,region_membership.tsv.gz}.
# From research/R run   Rscript 67_snp_blocks/section_67p9_region_choice.R

source("shared/precision.R")
source("63_chromatin_identity/retention.R")
folder <- "67_snp_blocks/tables"
out <- "67_snp_blocks/regional"
rna <- read.delim(file.path(folder,"rna_membership.tsv.gz"))
ub <- read.delim(file.path(folder,"ub_peak_sets.tsv.gz"))
lab_mask <- subset(read.delim(file.path(folder,"cre_exclusions.tsv")),chrom=="chr8")
data.table::setDTthreads(1L)

# 1. Keep three questions separate. The original core starts at
# 49 Mb. Minority sites suggest 47.5 Mb after inspecting depth groups.
# The later proposed flag covers the *broader* associated region.
# No lab mask is edited by this comparison.
regions <- data.frame(rule=c("initial_core","minority_core","extended_test","review_flag"),
                      lo=c(49,47.5,44,30)*1e6,hi=c(69,69,69,72)*1e6)
regions$bp <- regions$hi-regions$lo
regions$already_flagged <- vapply(seq_len(nrow(regions)),function(i) {
  a <- pmax(lab_mask$start,regions$lo[i])
  b <- pmin(lab_mask$end,regions$hi[i])
  sum(pmax(0,b-a))
},numeric(1))
regions$outside_list <- regions$bp-regions$already_flagged
print(regions)
write_precise(regions,file.path(out,"region_masks.tsv"))

# 2. Use the same backgrounds as the RNA test and the per-peak
# comparison. A positive label is a differential RNA call in either
# direction or an H2AK119ub gain. Retain the left-base repair from 67j4.
genes <- subset(rna,dataset %in% c("adult_core","p12_core"))
observations <- rbind(
  data.frame(assay=sub("_core","",genes$dataset),id=genes$gene_symbol,chrom=genes$chrom,
             start=genes$start,end=genes$end,positive=genes$significant),
  data.frame(assay="adult_H2AK119ub",id=as.character(ub$row_id),chrom=ub$chrom,
             start=ub$zero_based_start,end=ub$end,positive=ub$class=="up"))
observations$mid <- with(observations,(start+end)/2)
observations$listed <- FALSE
for (i in seq_len(nrow(lab_mask))) {
  mask <- with(observations,chrom=="chr8" & mid>=lab_mask$start[i] & mid<lab_mask$end[i])
  observations$listed <- observations$listed | mask
}

# 3. Use one fixed-margin conditional interval per region and assay.
# The 63 helper solves the same noncentral hypergeometric tail
# equations as for two-window read counts. These are sensitivities
# to post hoc boundaries and do not constitute independent tests.
compare <- function(d,rule) {
  inside <- d[[rule]]
  positive <- d$positive
  a <- sum(inside & positive)
  b <- sum(inside & !positive)
  c <- sum(!inside & positive)
  e <- sum(!inside & !positive)
  p <- fisher.test(rbind(c(a,b),c(c,e)))$p.value
  ci <- retained_odds(a,b,c,e,conditional=TRUE)
  data.frame(assay=d$assay[1],rule,inside=a+b,hits=a,outside=c+e,other_hits=c,
    flagged=sum(inside & d$listed),extra_hits=sum(inside & positive & !d$listed),
    sample_or=a*e/(b*c),conditional_or=ci[1],lo=ci[2],hi=ci[3],p,row.names=NULL)
}
tests <- list()
for (i in seq_len(nrow(regions))) {
  area <- regions[i,]
  observations[[area$rule]] <- with(observations,chrom=="chr8" & mid>=area$lo & mid<area$hi)
  tests[[area$rule]] <- do.call(rbind,lapply(split(observations,observations$assay),compare,rule=area$rule))
}
result <- do.call(rbind,tests)
print(result)
print(subset(observations,assay=="adult" & minority_core & !initial_core & positive))
write_precise(result,file.path(out,"region_results.tsv"))
write_precise(observations,file.path(out,"region_membership.tsv.gz"))
cat("Saved the four interval definitions and all support rows to",out,"\n")
