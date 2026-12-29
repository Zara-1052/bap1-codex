# 47_progression/section_47j_same_gene.R
# How often do the same gene records change in opposite directions?
# Unit: a chromosome, start, reported end and gene name at each age.
# Inputs: 06a releases, 47d identities, 47e common CpG contrasts.
# Outputs: 47_progression/tables/{release_comparison,cross_age_directions,
# release_exclusions}.tsv.gz and release_correlations.tsv.
# Working directory: research/R
# Rscript 47_progression/section_47j_same_gene.R

suppressPackageStartupMessages(library(dplyr))
source("shared/decimal_input.R")
source("shared/precision.R")
source("47_progression/directions.R")
tables <- "47_progression/tables"
reported <- "06_reported_regions/historical"
keys <- c("chrom","start","end","name")
fields <- c("mc_delta","hmc_delta","mc_q","hmc_q","num_contexts","mean_coverage")
states <- c("M-H+","M+H-","M-H-","M+H+","zero")
data.table::setDTthreads(2L)

# 1. Match the laboratory rows by coordinates and name. This preserves
# multiple loci for the same gene symbol. Verify that masks also agree.
release <- function(age) {
  file <- file.path(reported,paste0(age,"_genes.tsv.gz"))
  x <- tsv_decimal(file,c(keys,fields,"analysis"))
  names(x)[match(fields,names(x))] <- paste(age,fields,sep="_")
  x
}
early <- release("P12")
late <- release("adult")
both <- full_join(early,late,by=c(keys,"analysis"),relationship="one-to-one") %>%
  arrange(chrom,start,end,name,analysis,.locale="C") %>%
  mutate(available=case_when(is.na(P12_num_contexts) ~ "adult only",
                             is.na(adult_num_contexts) ~ "P12 only",TRUE ~ "both"))
print(count(both,available))
shared <- filter(both,available=="both") %>% dplyr::select(-available)
missing_age <- filter(both,available!="both")
print(head(missing_age[keys]))

# 2. Link the same autosomal bodies to common-dyad estimates. For
# this join only, express the GTF exclusive end as the last zero-based
# base. Each measurement keeps its own original interval.
mc <- tsv_decimal(file.path(tables,"genes_mc.tsv.gz"))
hmc <- tsv_decimal(file.path(tables,"genes_hmc.tsv.gz"))
key <- c("id","chrom","start","end","ncg")
stopifnot(identical(mc[key],hmc[key]))
coding <- readRDS("47_progression/measurements/genes.rds")
genes <- coding$regions
idx <- match(mc$id,genes$id)
stopifnot(!anyNA(idx),all(mc$chrom==genes$chrom[idx]),all(mc$start==genes$start[idx]),
          all(mc$end==genes$end[idx]),all(mc$ncg==genes$ncg[idx]))
matched <- mc %>% transmute(id,chrom,start,end=end-1L,name=genes$name[idx],ncg,
                P12_mc_common=y,P12_hmc_common=hmc$y,adult_mc_common=a,adult_hmc_common=hmc$a)
paired <- left_join(shared,matched,by=keys,relationship="one-to-one") %>%
  mutate(P12_both=P12_mc_q<.05 & P12_hmc_q<.05,
         adult_both=adult_mc_q<.05 & adult_hmc_q<.05)
print(count(paired,analysis,common=!is.na(id)))
reference <- genes %>% transmute(chrom,start,end=end-1L,name,ref_id=id,common_sites=ncg,clean)
without_common <- filter(paired,is.na(id)) %>%
  left_join(reference,by=keys,relationship="one-to-one") %>%
  mutate(available=case_when(is.na(ref_id) ~ "outside coding panel",!clean ~ "artifact or Cre",
                             common_sites<20 ~ "under 20 shared dyads",TRUE ~ "review"))
stopifnot(!any(without_common$available=="review"))
unpaired_dna <- anti_join(matched,shared,by=keys) %>% mutate(available="common only")
exclusions <- bind_rows(missing_age,without_common,unpaired_dna)
print(count(exclusions,available))
write_precise(exclusions,file.path(tables,"release_exclusions.tsv.gz"))
# The exchange table retains released differences as fractions.
# Common-grid measurements and all downstream cutoffs are in points.
write_precise(paired,file.path(tables,"release_comparison.tsv.gz"),9)
saveRDS(paired,file.path(tables,"release_comparison.rds"))

# 3. Compare rankings within the same intervals. The site set, count
# weights and historical right endpoint can all contribute to differences.
metrics <- c("P12_mc","P12_hmc","adult_mc","adult_hmc")
correlations <- bind_rows(lapply(metrics,function(mark) {
  eligible <- !is.na(paired[[paste0(mark,"_common")]])
  a <- paired[[paste0(mark,"_delta")]][eligible]*100
  b <- paired[[paste0(mark,"_common")]][eligible]
  data.frame(mark,n=sum(eligible),rho=cor(a,b,method="spearman"),same_direction=sum(sign(a)==sign(b)))
}))
print(correlations)
write_precise(correlations,file.path(tables,"release_correlations.tsv"))

# 4. Follow each of the five possible early labels into adulthood.
# The historical q-values determine selection in both measurement
# schemes. A larger threshold changes the direction labels only.
transition_table <- function(rows,cohort,scheme,threshold) {
  values <- if (scheme=="vendor") 100*rows[paste0(metrics,"_delta")] else rows[paste0(metrics,"_common")]
  early_sign <- factor(joint_sign(values[[1]],values[[2]],threshold),levels=states)
  adult_sign <- factor(joint_sign(values[[3]],values[[4]],threshold),levels=states)
  selected <- with(rows,list(all=rep(TRUE,nrow(rows)),P12_both=P12_both,adult_both=adult_both,
        both_ages=P12_both & adult_both,P12_only=P12_both & !adult_both,adult_only=adult_both & !P12_both))
  bind_rows(lapply(names(selected),function(selection) {
    ok <- selected[[selection]]
    tab <- table(early_sign[ok],adult_sign[ok])
    stopifnot(sum(tab)==sum(ok))
    data.frame(cohort,measurement=scheme,threshold,selection,
               early=rep(states,each=5),adult=rep(states,5),
               n=as.vector(t(tab)),early_total=rep(rowSums(tab),each=5),
               adult_total=rep(colSums(tab),5),population=sum(ok),row.names=NULL)
  }))
}
groups <- list(vendor=paired,clean=filter(paired,analysis),matched=filter(paired,analysis,!is.na(id)))
result <- list()
for (label in names(groups)) {
  measurements <- if (label=="matched") c("vendor","common") else "vendor"
  for (scheme in measurements) for (threshold in c(0,.5,1,2))
    result[[paste(label,scheme,threshold)]] <- transition_table(groups[[label]],label,scheme,threshold)
}
changes <- bind_rows(result)
print(filter(changes,cohort=="vendor",threshold==0,early=="M-H+",adult=="M+H-"))
write_precise(changes,file.path(tables,"cross_age_directions.tsv.gz"))
cat("Matching losses, correlations and transitions in",tables,"\n")
