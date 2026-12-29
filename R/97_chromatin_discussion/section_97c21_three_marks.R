# 97_chromatin_discussion/section_97c21_three_marks.R
# Which expressed genes have all three histone changes twice, and how often does their RNA fall?
# Unit    One expressed coding gene and its selected intragenic 4,001 bp summit window.
# Inputs  29c06 names, 29re18 eligibility, 10d joint adjusted adult RNA comparison, 29re02 marker arrays, 29r18 adult H3K27me3 tests and 01f, 02c labels.
# Outputs 97_chromatin_discussion/tables/three_{selection,names,genes,rates,donors,cohort}.tsv.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c21_three_marks.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)

folder <- "29_residue/tables"
sites <- read.delim(file.path(folder,"recount_eligibility.tsv.gz"))
expression <- read.delim("10_rna/tables/salmon_joint_adjusted_adult_genotype.tsv")
markers <- readRDS(file.path(folder,"marker_arrays.rds"))
tests <- as.data.frame(readRDS("29_raw/tables/precision/raw_adult_site_map30.rds"))
mouse_map <- read.delim("02_chromatin_signals/tables/k36_to_pools.tsv")
pools <- read.delim("01_measurements/tables/adult_evoC.tsv")
minimum <- 100
fdr <- .05
me1_cut <- .25
k36_cut <- .1

# 1. A 4,001 bp interval must fit one coding gene in vM10 and
# vM25, with matching ID and strand. Pick the summit with highest
# control H3K27ac, resolving ties by the smaller coordinate.
candidates <- sites %>% filter(same) %>% arrange(desc(ac_c),center) %>%
   mutate(chosen=!duplicated(ensembl))
stopifnot(all(candidates$hits25==1 & candidates$hits10==1 & candidates$contained25 &
              candidates$contained10),all(candidates$chosen==candidates$strongest))
chosen <- filter(candidates,chosen)
displaced <- filter(candidates,!chosen)
missing <- anti_join(chosen,expression,by=c("id10"="gene_id"))
if(nrow(missing)) { print(missing[1,]);stop("RNA identity not found") }
model <- expression %>% select(gene_id,gene_id_unversioned,gene_symbol,baseMean,in_model,log2FoldChange,padj)
roster <- left_join(chosen,model,by=c("id10"="gene_id"),relationship="one-to-one") %>%
   mutate(enrolled=in_model & baseMean>=minimum)
stopifnot(all(roster$ensembl==roster$gene_id_unversioned),all(roster$enrolled==roster$included))
eligible <- filter(roster,enrolled)
# The published gene symbol follows vM25. Retain vM10's RNA
# name alongside it because some stable identities have changed names.
labels <- read.delim("29_coding/tables/timing_candidates.tsv.gz") %>%
    select(id10,id25,ensembl,landmark,name)
eligible <- left_join(eligible,labels,by=c("id10","ensembl","landmark"),relationship="one-to-one")
stopifnot(!anyNA(eligible$id25),!anyNA(eligible$name))
aliases <- filter(eligible,name!=gene_symbol) %>%
    select(landmark,id10,gene_symbol,id25,name)
print(head(aliases))
write_precise(aliases,file.path(out,"three_names.tsv"))
selection <- data.frame(sites=nrow(sites),same_gene=nrow(candidates),displaced=nrow(displaced),
   selected=nrow(chosen),outside_model=sum(!roster$in_model),
   below_minimum=sum(roster$in_model & !roster$enrolled),eligible=nrow(eligible),
   minimum_base_mean=minimum,fdr_below=fdr,me1_min_decline=me1_cut,k36_min_change=k36_cut)
print(selection)
write_precise(selection,file.path(out,"three_selection.tsv"))

# 2. In each of two disjoint library sets require declines larger
# than 0.25 log2(CPM + 0.25) for H3K27me1 and 0.1 log2(1 + track)
# for H3K36me3, plus an H3K36me2 rise greater than 0.1 on the
# latter scale. Equality at a cutoff fails the criterion.
i <- match(eligible$landmark,markers$sites$landmark)
stopifnot(!anyNA(i),all(eligible$center==markers$sites$center[i]))
plan <- markers$plans[[1]]
print(plan)
signal <- markers$signal
delta <- function(x,pairs) rowMeans(x[i,2,pairs]-x[i,1,pairs])
calls <- eligible %>% transmute(landmark,chrom,center,id10,id25,gene=name,rna_symbol=gene_symbol,
    use_me1=delta(signal$m,plan$me1),held_me1=delta(signal$m,plan$me1_hold),
    use_tri=delta(signal$k36me3,plan$tri),held_tri=delta(signal$k36me3,plan$k36_hold),
    use_k=delta(signal$k,plan$di),held_k=delta(signal$k,plan$k36_hold),
    me1=use_me1< -me1_cut & held_me1< -me1_cut,
    tri=use_tri< -k36_cut & held_tri< -k36_cut,
    di=use_k>k36_cut & held_k>k36_cut,
    code=4L*me1+2L*tri+di,confirmed=me1 & tri & di,
    baseMean,log2FoldChange,padj,down=is.finite(padj) & padj<fdr & log2FoldChange<0)
print(filter(calls,gene=="Pcdh9"))

# 3. A gene can gain H3K27me3 yet still have a low mutant
# level. Gain and endpoint tests use separate multiplicity
# adjustments. Preserve untested sites in the denominators.
level <- tests %>% filter(primary) %>%
  transmute(landmark,chrom,center,level,cutoff,endpoint_fdr,logFC,FDR,
     low=is.finite(endpoint_fdr) & endpoint_fdr<fdr & level<cutoff,
     gain=is.finite(FDR) & FDR<fdr & logFC>0)
genes <- left_join(calls,level,by=c("landmark","chrom","center"),relationship="one-to-one")
stopifnot(!anyNA(genes$cutoff),!anyDuplicated(genes$id10))
rates <- genes %>% group_by(confirmed) %>%
   summarise(n=n(),down=sum(down),low_gain=sum(low & gain),low=sum(low),gain=sum(gain),.groups="drop") %>%
   mutate(percent=100*down/n)
stopifnot(sum(rates$low_gain)==sum(genes$low & genes$gain))
print(rates)
cat(sum(genes$confirmed & genes$down),"of",sum(genes$down),"supported decreases\n")
write_precise(genes,file.path(out,"three_genes.tsv"))
write_precise(rates,file.path(out,"three_rates.tsv"))

# 4. Both H3K36 assays draw on the same adult mice. The second
# set uses the same pair numbers for the two marks. Shared DNA
# pools cannot serve as independent animal-level replication.
key <- c("tag","sex","condition","rep","dob","sample","batch")
di <- filter(mouse_map,mark=="k36me2")
tri <- filter(mouse_map,mark=="k36me3")
shared <- inner_join(di,tri,by=key,relationship="one-to-one",suffix=c("_me2","_me3"))
stopifnot(nrow(shared)==nrow(di),nrow(shared)==nrow(tri),!anyDuplicated(shared$tag))
donors <- shared %>% select(all_of(key),track_me2,track_me3,mismatch_me2,mismatch_me3) %>%
   left_join(select(pools,tag,sample,batch,sex,condition,source),
     by=c("tag","sample","batch","sex","condition"),relationship="one-to-one") %>% mutate(selection=case_when(rep %in% plan$di ~ "me2",
     rep %in% plan$tri ~ "me3",rep %in% plan$k36_hold ~ "confirmation"))
stopifnot(!anyNA(donors$selection),!anyNA(donors$source))
cohort <- donors %>% group_by(sample,batch,condition,sex) %>%
   summarise(mice=n_distinct(tag),.groups="drop") %>%
  left_join(count(pools,sample,batch,name="registered"),by=c("sample","batch"),relationship="one-to-one")
stopifnot(all(cohort$mice==cohort$registered))
print(cohort)
print(filter(donors,mismatch_me2 | mismatch_me3))
write_precise(donors,file.path(out,"three_donors.tsv"))
write_precise(cohort,file.path(out,"three_cohort.tsv"))
cat("Saved the selected genes, RNA event rates and donor labels in",out,"\n")
