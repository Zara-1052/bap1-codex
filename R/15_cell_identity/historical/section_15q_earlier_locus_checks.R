# 15_cell_identity/historical/section_15q_earlier_locus_checks.R
# Historical comparison. Where did earlier Eomes locus checks lose a promoter or report an undefined test?
# Unit    A gene-by-track estimate, a WGBS library pair, or a 1 kb tile comparison
# Inputs  03 M25 promoters, 15e RNA keys and 15i–j individual signals and CpGs
# Outputs 15_cell_identity/historical/{promoter_names,earlier_promoters,pilot_overlap,
#         constant_windows}.tsv
# From research/R in mariner_env run   Rscript 15_cell_identity/historical/section_15q_earlier_locus_checks.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("shared/measurements.R")
source("20_fragments/library_contrasts.R")
tables <- "15_cell_identity/tables"
out <- "15_cell_identity/historical"
genes <- read_panel("genes","tss")
rna <- read.delim(file.path(tables,"gene_context.tsv.gz"),na.strings="")
profiles <- read.delim(file.path(tables,"sorted_promoters.tsv"))
details <- read.delim(file.path(tables,"cg_local.tsv.gz"),check.names=FALSE)
pilot <- read.delim(file.path(tables,"cg_wgbs.tsv"))
chromatin <- read.delim(file.path(tables,"locus_libraries.tsv.gz"))
dna <- read.delim(file.path(tables,"locus_dna.tsv.gz"))

# 15q.1  Match the published markers first by name, then by stable ID
# In the earlier sorted H3K27ac query, failure to find a symbol in the
# newer annotation removed that promoter from every independent track.
six <- filter(rna,det_UBC>=350,frac_UBC>=.45)
targets <- c("Eomes","Gabra6","Zic1","Dnmt1","Bap1","Hcrtr2",six$gene)
ids <- rna$gene_id_unversioned[match(targets,rna$gene)]
name_match <- genes$name %in% targets
id_match <- genes$ensembl %in% ids
stopifnot(!anyDuplicated(targets),!anyDuplicated(genes$ensembl[id_match]),
          !anyDuplicated(genes$name[name_match]),sum(id_match)==length(ids))
j <- match(ids,genes$ensembl)
matches <- data.frame(early_name=targets,stable_id=ids,current_name=genes$name[j],
                      old_lookup=targets %in% genes$name,
                      current_lookup=ids %in% genes$ensembl)
print(filter(matches,!old_lookup))
older <- profiles %>% filter(gene %in% genes$name[name_match])
stopifnot(setequal(older$gene,genes$name[name_match]),!anyDuplicated(older[c("gene","file")]))
write_precise(matches,file.path(out,"promoter_names.tsv"))
write_precise(older,file.path(out,"earlier_promoters.tsv"))

# 15q.2  Reconstruct the first pilot pair and its comparison column
# The laboratory condition label is "mutant". The first code looked
# up "adult_mut_sum" only after finding a nonempty WGBS intersection.
# A comparison without usable CpGs stays missing.
stopifnot(!"adult_mut_sum" %in% names(details),"adult_mutant_sum" %in% names(details))
covered <- function(id) details[[paste0(id,"_m")]]+details[[paste0(id,"_u")]]>0L
measure <- function(i) {
  r <- pilot[i,]
  use <- details$pos>=r$start & details$pos<r$end & covered(r$ctrl) & covered(r$mut)
  changes <- float32(details$adult_mutant_sum[use]-details$adult_control_sum[use])
  data.frame(r[c("region","ctrl","mut")],overlap=sum(use),
     used_corrected_name=any(use),first_dyad=if(any(use)) min(details$pos[use]) else NA_integer_,
     evoC_pp=if(any(use)) float32(mean(changes)) else NA_real_)
}
recovered <- bind_rows(lapply(seq_len(nrow(pilot)),measure))
print(recovered[which(recovered$used_corrected_name)[1],])
write_precise(recovered,file.path(out,"pilot_overlap.tsv"))

# 15q.3  Inspect constant observations before dividing by a standard error
# At constant signal every balanced allocation gives the same zero
# difference. A t statistic would be zero divided by zero. Separate
# the scope of that test from the descriptive difference.
signals <- bind_rows(
  chromatin %>% filter(region=="tile") %>%
    transmute(start,end,mark,stage,scale,value,mutant=condition=="mut",stratum=as.character(batch)),
  dna %>% filter(region=="tile") %>%
    transmute(start,end,mark,stage,scale,value,mutant=condition=="mutant",stratum=paste(sex,batch)))
keys <- c("start","end","mark","stage","scale")
constant <- signals %>% group_by(across(all_of(keys))) %>%
  filter(n_distinct(value)==1L) %>% ungroup()
tests <- function(d) {
  allocations <- balanced_assignments(d$stratum,d$mutant)
  means <- colSums(allocations*d$value)/colSums(allocations)-
       colSums((!allocations)*d$value)/colSums(!allocations)
  stopifnot(all(abs(means)<1e-12))
  data.frame(n_ctrl=sum(!d$mutant),n_mut=sum(d$mutant),strata=n_distinct(d$stratum),
     group_value=d$value[1],delta=mean(d$value[d$mutant])-mean(d$value[!d$mutant]),
     standard_error=0,defined_t=FALSE,balanced_labels=ncol(allocations),
     tied_labels=sum(abs(means)<1e-12))
}
results <- constant %>% group_by(across(all_of(keys))) %>% group_modify(~tests(.x)) %>% ungroup()
print(results)
write_precise(results,file.path(out,"constant_windows.tsv"))
cat("Saved the earlier promoter and flank checks and",nrow(results),"invariant windows in",out,"\n")
