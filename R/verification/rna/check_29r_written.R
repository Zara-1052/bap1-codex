# Rscript verification/rna/check_29r_written.R
# Numerical statements in investigations/polycomb/within_rna.md.
source("verification/rna/within_checks.R")
source("verification/rna/printed_claims.R")
read_current <- function(k) fread(file.path(tables,within_file(k)),na.strings="NA")
raw <- read_current("validation")
parts <- read_current("parts")
rejected <- fread(file.path(tables,"unmatched_introns.tsv"))
effects <- read_current("effects")
support <- read_current("support")[minimum_bp==10000L]
before <- fread("29_within_rna/tables/nominations_k36.tsv.gz",showProgress=FALSE)
amount <- read_current("decomposition")[empty=="carry"]
omissions <- read_current("influence")
distribution <- read_current("distribution")[driver=="k36" & source=="opposite"]
records <- list()
record <- function(label,value,written,counts=FALSE)
  records[[length(records)+1L]] <<- printed_claim(label,value,written,counts)
record("raw annotation",c(libraries=nrow(raw),overlaps=sum(parts$block>=0)+nrow(rejected),rejected=nrow(rejected)),
       "14 53040 4",TRUE)
record("raw counts",c(intact=raw$n_intact[1L],comparisons=sum(raw$measurements),deciles=raw$n_deciles[1L],
       original=sum(raw$old_assigned),split=sum(raw$assigned),sense=sum(raw$assigned_blocks),
       opposite=sum(raw$opposite)),"55742 3121552 65516 68769115 68379111 46933786 166482",TRUE)
record("mean retained percent",c(k36=support[driver=="k36",100*mean(retained)],
       me1=support[driver=="me1",100*mean(retained)]),"97.5 97.3")
record("independent K36 gap",c(after=support[driver=="k36",mean(held)],
       before=before[,sum(weight*held_gap)/uniqueN(split)]),"0.107 0.108")
for (assay in c("k36","me1")) {
  first <- effects[driver==assay & minimum_bp==10000L & measure=="meanlog" & source=="sense"]
  second <- effects[driver==assay & minimum_bp==10000L & measure=="ratio" & source=="sense"]
  record(paste(assay,"sample"),c(genes=first$n_genes,blocks=first$n_blocks,df=first$df),
         if (assay=="k36") "1439 6354 8" else "1421 3953 8",TRUE)
  record(paste(assay,"within-sense"),c(log=first$estimate,low=first$low,high=first$high,
       chr_low=first$chr_low,chr_high=first$chr_high,ratio=second$estimate,
       ratio_low=second$low,ratio_high=second$high),if (assay=="k36")
       "-0.009 -0.017 -0.001 -0.022 0.003 -0.064 -0.069 -0.059" else
       "0.032 0.022 0.043 0.018 0.048 0.033 0.030 0.036")
  record(paste(assay,"gene directions"),c(negative=first$n_negative,positive=first$n_positive,
       tied=first$n_genes-first$n_negative-first$n_positive,minimum=support[driver==assay,min(n)],
       maximum=support[driver==assay,max(n)]),if (assay=="k36") "727 708 4 1411 1418" else "652 765 4 1411 1413",TRUE)
  record(paste(assay,"median"),first$median_gene_difference,if (assay=="k36") "-0.0006" else "0.0095")
  sensitivity <- effects[driver==assay & source=="sense" & measure=="meanlog" & minimum_bp!=10000L]
  strict <- effects[driver==assay & source=="no_clip_or_insertion" & measure=="meanlog" & minimum_bp==10000L]
  record(paste(assay,"sequence and clipping"),c(sensitivity$estimate,strict$estimate,strict$low,strict$high),
          if (assay=="k36") "-0.009 -0.008 -0.014 -0.045 0.016" else "0.032 0.034 0.057 0.037 0.076")
  record(paste(assay,"five removed"),omissions[driver==assay & source=="sense" & drop==5L,ratio],
         if (assay=="k36") "-0.037" else "0.031")
}
record("H3K27me3 primary response",effects[driver=="k36" & source=="adult" & measure=="meanlog" &
               minimum_bp==10000L,estimate],"-0.079")
decompose <- function(assay,label,text)
  record(paste(assay,label),amount[driver==assay & source=="sense" & metric==label,c(estimate,chr_lo,chr_hi)],text)
decompose("k36","amount","-0.055 -0.079 -0.031")
decompose("k36","within","-0.009 -0.018 0.0002")
decompose("k36","fixed_fraction","0.007 -0.117 0.131")
decompose("me1","within","0.017 0.006 0.027")
decompose("me1","fixed_fraction","0.376 0.150 0.602")
anti <- effects[driver=="k36" & minimum_bp==10000L & source=="opposite" & measure=="meanlog"]
record("opposite abundance",c(100*anti$zero_upper,100*anti$zero_lower,anti$estimate,anti$low,anti$high,
       anti$chr_low,anti$chr_high),"84.5 83.3 0.023 0.010 0.036 0.005 0.039")
for (condition in c("any","old_assigned_at_least_1","old_assigned_at_least_2"))
  record(paste("opposite",condition),distribution[exclude=="all" & measure==condition,c(estimate,low,high)],
     switch(condition,any="1.07 0.34 1.80",old_assigned_at_least_1="0.87 0.32 1.41",
        old_assigned_at_least_2="0.24 -0.01 0.49"))
for (filt in c("opposite_annotation","noncoding_check")) {
  pick <- distribution[measure=="logHalf" & exclude==filt]
  record(paste(filt,"support"),pick$n_genes,if (filt=="opposite_annotation") "1401" else "726",TRUE)
  record(paste(filt,"result"),c(pick$estimate,pick$low,pick$high),
         if (filt=="opposite_annotation") "0.023 0.012 0.034" else "0.025 -0.003 0.053")
}
record("any missing arm",amount[driver=="k36" & source=="opposite" & metric=="total",c(any_zero,genes)],
       "1269 1439",TRUE)
stopifnot(distribution[measure=="constant_fraction" & exclude=="all",estimate]<0)
save_claims(records,"verification/rna/29r_written.tsv")
