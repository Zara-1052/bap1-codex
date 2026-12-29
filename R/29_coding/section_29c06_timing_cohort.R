# 29_coding/section_29c06_timing_cohort.R
# Which genes have a single active-site assignment that can be checked against RNA at both ages?
# Unit    One 4,001 bp H2AK119ub window, then one candidate summit per gene.
# Inputs  29a3 active sites, current and RNA-era GENCODE, 10 joint adjusted contrasts.
# Outputs 29_coding/tables/ site assignments, unmatched windows and modeled candidates.
# From research/R in mariner_env run
# Rscript 29_coding/section_29c06_timing_cohort.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/anchor_regions.R")
out <- "29_coding/tables"
sites <- fread("29_polycomb/tables/eligibility/active_sites.tsv.gz")
current <- m25()
earlier <- m10()
rna <- "10_rna/tables"
contrasts <- c("early_genotype","adult_genotype","genotype_age_interaction")
windows <- centered_region(sites,2000L)

# 29c06.1  Admit a site only when its whole interval fits one gene ----
# A second gene overlapping even one base makes the assignment
# ambiguous. Apply the same rule in both releases before checking IDs.
assign_one <- function(genes) {
  paired <- matches(windows,genes)
  i <- paired$i
  j <- paired$j
  hits <- tabulate(i,nbins=nrow(windows))
  fits <- hits[i]==1L & windows$start[i]>=genes$start[j] & windows$end[i]<=genes$end[j]
  index <- rep(NA_integer_,nrow(windows))
  index[i[fits]] <- j[fits]
  list(index=index,hits=hits)
}
a <- assign_one(current)
b <- assign_one(earlier)
duplicates <- earlier[, .N,by=gene_id_unversioned][N>1L,gene_id_unversioned]
cross <- sites[,.(landmark,chrom,center,row,ac_c)]
cross[,n25:=a$hits]
cross[,n10:=b$hits]
cross[,id25:=current$gene_id[a$index]]
cross[,id10:=earlier$gene_id[b$index]]
cross[,ensembl:=current$ensembl[a$index]]
cross[,id10_unversioned:=earlier$gene_id_unversioned[b$index]]
cross[,strand:=current$strand[a$index]]
cross[,strand10:=earlier$strand[b$index]]
cross[,same:=!is.na(id25) & !is.na(id10) & ensembl==id10_unversioned &
              strand==strand10 & !id10_unversioned %in% duplicates]
print(cross[,.(windows=.N,agree=sum(same)),by=.(current=!is.na(id25),earlier=!is.na(id10))])
print(head(cross[!is.na(id25) & !is.na(id10) & !same]))
write_precise(cross,file.path(out,"timing_assignments.tsv.gz"))

# 29c06.2  Prefer the most acetylated eligible site in each gene ----
# Order by the control mean log2(1 + signal). On ties keep the
# smaller genomic centre. Never consult RNA to choose between sites.
eligible <- cross[same==TRUE]
setorder(eligible,-ac_c,center)
eligible[,chosen:=!duplicated(ensembl)]
write_precise(eligible[chosen==FALSE],file.path(out,"other_gene_summits.tsv.gz"))
chosen <- eligible[chosen==TRUE,.(landmark,chrom,center,row,ensembl,id10,id25,strand,ac_c)]
stopifnot(!anyDuplicated(chosen$ensembl),!anyDuplicated(chosen$id10))
gene <- current[match(chosen$ensembl,ensembl)]
chosen[,name:=gene$name]
chosen[,length:=gene$end-gene$start]
chosen[,pos:=abs(center-gene$tss)/length]
chosen[,lnbp:=log(length)]

# 29c06.3  Require the same modeled identifier at both ages ----
# The unversioned gene guards identity. The versioned vM10 ID
# retrieves the actual fit in the joint DESeq2 model.
for (name in contrasts) {
  model <- fread(file.path(rna,paste0("salmon_joint_adjusted_",name,".tsv")),na.strings="NA")
  stopifnot(!anyDuplicated(model$gene_id))
  z <- model[match(chosen$id10,gene_id)]
  stopifnot(all(z$gene_id_unversioned==chosen$ensembl))
  chosen[,(paste0("log2_",name)):=z$log2FoldChange]
  chosen[,(paste0("se_",name)):=z$lfcSE]
  chosen[,(paste0("padj_",name)):=z$padj]
  if (name==contrasts[1]) {
    chosen[,baseMean:=z$baseMean]
    chosen[,model:=z$in_model]
  } else stopifnot(isTRUE(all.equal(chosen$baseMean,z$baseMean,tolerance=1e-6)),
                   all(chosen$model==z$in_model))
}
available <- chosen$model & complete.cases(chosen[,paste0("log2_",contrasts),with=FALSE])
candidates <- chosen[available]
candidates[,expressed:=baseMean>=100]
stopifnot(max(abs(candidates$log2_adult_genotype-candidates$log2_early_genotype-
                  candidates$log2_genotype_age_interaction))<1e-6)
cat(nrow(chosen),"distinct matched genes,",nrow(candidates),"with RNA,",sum(candidates$expressed),
    "with mean at least 100\n")
print(head(candidates[expressed==TRUE,.(landmark,ensembl,name,ac_c,baseMean)]))
write_precise(chosen[!available],file.path(out,"timing_not_modeled.tsv"))
write_precise(candidates,file.path(out,"timing_candidates.tsv.gz"))
