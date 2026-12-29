# 29_coding/section_29c07_gene_roster.R
# Which current coding genes match a measured RNA gene and an earlier RefSeq test?
# Unit    One autosomal coding gene, keeping partial, duplicated and unmatched assignments.
# Inputs  29c05 masked spans, 29c06 gene assignments, 29a4 disjoint interiors, 10 joint RNA results.
# Outputs 29_coding/tables/ coding_genes.tsv.gz, reciprocal support and 701-site cohort.
# From research/R in mariner_env run
# Rscript 29_coding/section_29c07_gene_roster.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/anchor_regions.R")
out <- "29_coding/tables"
genes <- readRDS(file.path(out,"gene_eligibility.rds"))
reference <- fread(file.path(out,"coding_references.tsv.gz"),na.strings="NA")
candidate <- fread(file.path(out,"timing_candidates.tsv.gz"),na.strings="NA")[expressed==TRUE]
interior <- fread("29_polycomb/tables/interior/genes.tsv.gz")[definition=="disjoint"]
rna <- "10_rna/tables"
masks <- readRDS(file.path(out,"masks.rds"))

# 29c07.1  Identify reciprocal RefSeq coverage without using test status ----
# Start with coding-containing unions, then require that at least
# 80% of each interval lies in the other. Two genes can meet this
# criterion for the same union. Neither gets the archived call.
parent <- reference[coding_member==TRUE]
hit <- matches(genes,parent)
i <- hit$i
j <- hit$j
overlap <- pmin(genes$end[i],parent$end[j])-pmax(genes$start[i],parent$start[j])
mapping <- data.table(id=genes$id[i],ref=parent$id[j],
                      min_overlap=overlap/pmax(genes$gene_bp[i],parent$gene_bp[j]))
mapping[,passes:=min_overlap>=.80]
mapping[,n_comparable:=sum(passes),by=ref]
stopifnot(!anyDuplicated(mapping[passes==TRUE,id]))
assignment <- mapping[passes & n_comparable==1L,.(id,ref,min_overlap)]
print(mapping[passes & n_comparable>1L][1:min(.N,5L)])
write_precise(mapping,file.path(out,"reference_choices.tsv.gz"))
k <- match(genes$id,assignment$id)
genes[,ref:=assignment$ref[k]]
genes[,min_overlap:=assignment$min_overlap[k]]
p <- match(genes$ref,parent$id)
for (field in c("reported","encode_v2","Fold","FDR","NR","NM","n_tx"))
  genes[,(field):=parent[[field]][p]]

# 29c07.2  Match M10 directly on ID, chromosome and strand ----
# A duplicated unversioned M10 ID is ambiguous. Only reciprocal
# coverage and complete coefficients determine RNA eligibility.
earlier <- m10()
earlier[,copies:=.N,by=gene_id_unversioned]
rna_eligible <- earlier[copies==1L]
location <- rna_eligible[genes,on=c(gene_id_unversioned="ensembl","chrom","strand"),which=TRUE]
genes[,id10:=rna_eligible$gene_id[location]]
genes[,name10:=rna_eligible$gene_symbol[location]]
genes[,start10:=rna_eligible$start[location]]
genes[,end10:=rna_eligible$end[location]]
genes[,minimum_reciprocal10:=pmax(0,pmin(end,end10)-pmax(start,start10))/pmax(gene_bp,end10-start10)]
contrasts <- c(early="early_genotype",adult="adult_genotype",interaction="genotype_age_interaction")
for (tag in names(contrasts)) {
  fit <- fread(file.path(rna,paste0("salmon_joint_adjusted_",contrasts[tag],".tsv")),na.strings="NA")
  stopifnot(!anyDuplicated(fit$gene_id))
  idx <- match(genes$id10,fit$gene_id)
  genes[,(paste0(tag,"_lfc")):=fit$log2FoldChange[idx]]
  genes[,(paste0(tag,"_se")):=fit$lfcSE[idx]]
  genes[,(paste0(tag,"_q")):=fit$padj[idx]]
  if (tag=="early") genes[,baseMean:=fit$baseMean[idx]] else
    stopifnot(isTRUE(all.equal(genes$baseMean,fit$baseMean[idx],tolerance=1e-6)))
}
genes[,paired_rna:=complete.cases(early_lfc,adult_lfc,interaction_lfc) & minimum_reciprocal10>=.80]
genes[,expressed:=paired_rna & baseMean>=100]
stopifnot(!anyNA(genes$paired_rna),!anyNA(genes$expressed),
  max(abs(genes[paired_rna==TRUE,adult_lfc-early_lfc-interaction_lfc]))<1e-6)

# 29c07.3  Derive the separate gene-location cohort ----
# The 2 kb TSS interval is half open. It must be clear of masks
# and disjoint from the local 4,001 bp H2AK119ub site. A low
# interior count excludes a gene even when the promoter is clean.
g <- genes[match(candidate$ensembl,ensembl)]
stopifnot(all(g$gene_id==candidate$id25),all(g$chrom==candidate$chrom))
promoter <- data.table(chrom=g$chrom,start=g$tss-1000L,end=g$tss+1000L)
local <- centered_region(candidate,2000L)
candidate[,tss25:=g$tss]
candidate[,promoter_ok:=(promoter$start>=local$end | promoter$end<=local$start) &
                       clear_of_masks(promoter,masks)]
candidate[,body_ok:=clear_of_masks(g,masks)]
candidate[,interior_tiles:=interior$tiles[match(ensembl,interior$ensembl)]]
candidate[,interior_ok:=!is.na(interior_tiles) & interior_tiles>=5L]
genes[,in_701:=ensembl %in% candidate[promoter_ok & interior_ok,ensembl]]
print(table(candidate$promoter_ok,candidate$interior_ok))
print(genes[,.(genes=.N,with_rna=sum(paired_rna),expressed=sum(expressed),earlier_set=sum(in_701)),by=eligible])
print(genes[name %in% loci,.(name,gene_bp,retained_bp,reported,eligible,expressed,in_701,adult_lfc)])
write_precise(candidate,file.path(out,"promoter_eligibility.tsv.gz"))
write_precise(genes,file.path(out,"coding_genes.tsv.gz"))
cat("Saved per-gene eligibility and matched RefSeq records in",out,"\n")
