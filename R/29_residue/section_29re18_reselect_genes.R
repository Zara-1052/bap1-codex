# 29_residue/section_29re18_reselect_genes.R
# Can the 760 genes be recovered by independent overlap tests and original BigWig base values?
# Unit    a 4,001 bp active summit checked against two gene annotations and five adult control H3K27ac tracks
# Inputs  29j site IDs, 03 and 10 coding annotations, 02 track roster and adult RNA models
# Outputs 29_residue/tables/ recount_eligibility.tsv.gz, recount_genes.tsv and recount_ac_sources.tsv
# From research/R in mariner_env run
# Rscript 29_residue/section_29re18_reselect_genes.R

library(data.table)
setDTthreads(1L)
source("29_residue/recount_windows.R")
out <- recount_root
d <- fread("29_joint/tables/joint_sites_all.tsv.gz",select=c("landmark","chrom","center"))
d[,c("start","end"):=list(center-2000L,center+2001L)]
v25 <- m25()
v10 <- m10()
rna <- "10_rna/tables"
assigned <- fread(file.path(out,"residue_genes_initial_locations.tsv"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 29re18.1  Classify every overlap before comparing gene names ----
# A sole overlap is insufficient unless the interval lies
# entirely inside the coding gene in each annotation.
a <- individual_gene(d,v25)
b <- individual_gene(d,v10)
v <- v25[a$index]
u <- v10[b$index]
ambiguous <- v10[,.(copies=.N),by=gene_id_unversioned][copies>1L,gene_id_unversioned]
d[,c("hits25","hits10","contained25","contained10"):=
    list(a$overlaps,b$overlaps,!is.na(a$index),!is.na(b$index))]
d[,c("id10","ensembl"):=list(u$gene_id,v$ensembl)]
d[,same:=contained25 & contained10 & ensembl==u$gene_id_unversioned &
        v$strand==u$strand & !ensembl %in% ambiguous]
d[,length:=v$end-v$start]
d[,pos:=abs(center-ifelse(v$strand=="+",v$start,v$end-1L))/length]
print(d[,.N,by=.(contained25,contained10,same)])

# 29re18.2  Reselect by control acetylation before applying the RNA cutoff ----
# Rank by the mean of five log2(1 + interval mean) values,
# breaking ties by the smaller summit coordinate. Keep one
# position per gene. Retain expression base mean at least 100.
roster <- reference_catalog[mark=="ac" & condition=="ctrl"][order(replicate)]
measured <- measure_tracks(roster,d,workers)
d[,ac_c:=float32(rowMeans(measured$signal))]
ranked <- d[same==TRUE][order(-ac_c,center)]
chosen <- ranked[!duplicated(ensembl)]
model <- fread(file.path(rna,"salmon_joint_adjusted_adult_genotype.tsv"))
i <- match(chosen$id10,model$gene_id)
stopifnot(!anyNA(i),!anyDuplicated(model$gene_id),
         identical(model$gene_id_unversioned[i],chosen$ensembl))
enrolled <- chosen[which(model$in_model[i] & model$baseMean[i]>=100)]
d[,strongest:=landmark %in% chosen$landmark]
d[,included:=landmark %in% enrolled$landmark]
print(d[same==TRUE,.(genes=uniqueN(ensembl),sites=.N),by=.(strongest,included)])
for (term in c("early_genotype","adult_genotype","genotype_age_interaction")) {
  model <- fread(file.path(rna,paste0("salmon_joint_adjusted_",term,".tsv")))
  hit <- model[match(enrolled$id10,gene_id)]
  stopifnot(all(hit$in_model & is.finite(hit$log2FoldChange)))
}
write_precise(cbind(d,measured$signal),file.path(out,"recount_eligibility.tsv.gz"))

# 29re18.3  Align the independently selected rows to the established gene roster ----
stopifnot(setequal(enrolled$landmark,assigned$landmark),!anyDuplicated(enrolled$id10))
j <- match(assigned$landmark,d$landmark)
fields <- c("landmark","chrom","center","start","end","id10","ensembl","length","pos","ac_c")
result <- cbind(d[j,..fields],measured$signal[j])
for (field in fields[1:8]) stopifnot(all(result[[field]]==assigned[[field]]))
stopifnot(max(abs(result$pos-assigned$pos))<1e-6,max(abs(result$ac_c-assigned$ac_c))<1e-6)
write_precise(result,file.path(out,"recount_genes.tsv"))
write_precise(measured$info,file.path(out,"recount_ac_sources.tsv"))
cat("Recovered",nrow(result),"site-to-gene assignments in",out,"\n")
