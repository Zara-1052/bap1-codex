# 29_polycomb/section_29l1_four_groups.R
# Can H3K27me1 and H3K36me2 changes be evaluated independently at the
# same active H2AK119ub-gain sites?
# Unit: one eligible site, or one selected site per expressed gene.
# Inputs: the two genotype-by-sample signal arrays and covariates,
# the earlier timing cohort and the 10d RNA model tables.
# Outputs: tables/four_groups/ retained and connected site rosters, feature
# matrices, separate RNA samples and all 288 assignment plans.
# Working directory: research/R
# Rscript 29_polycomb/section_29l1_four_groups.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("shared/precision.R")
original <- "../investigations/polycomb/results"
panel_path <- Sys.getenv("BAP1_POLYCOMB_PANEL")
incoming <- if (nzchar(panel_path)) panel_path else original
rna <- Sys.getenv("BAP1_POLYCOMB_RNA","10_rna/tables")
out <- file.path("29_polycomb/tables/four_groups",if(nzchar(panel_path))"connected" else "retained")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
archive <- file.path(original,"rebalance")
arms <- c("lowM_lowK","lowM_highK","highM_lowK","highM_highK")
design <- c(1L,2L,4L)
reserved <- c(3L,5L,6L,7L)
if (nzchar(panel_path)) {
  x <- readRDS(file.path(panel_path,"four_input.rds"))
  signals <- x$signals
  d <- x$sites
  follow <- x$follow
  samples <- x$samples
} else {
  # Isolate the weighting step using the frozen measurements before
  # replacing them with a connected pass through the earlier sections.
  signals <- read_npz(file.path(archive,"arrays.npz"))
  d <- as.data.table(read_parquet(file.path(archive,"d.parquet")))
  follow <- as.data.table(read_parquet(file.path(archive,"follow.parquet")))
  samples <- fread(file.path(archive,"libraries.tsv"))
}
stopifnot(identical(signals$landmark,d$landmark),all(signals$center==d$center),all(signals$chrom==d$chrom),
          !anyDuplicated(d$landmark),nrow(follow)==nrow(d),all(signals$m==signals$me1_log))
stopifnot(identical(samples[assay=="k",sex],rep(rep(c("M","F"),each=3L),2L)),
          identical(samples[assay=="me1",age],rep(rep(c("P63","P78"),each=2L),2L)))
cat(nrow(d),"active sites and",nrow(samples),"fragment or signal samples\n")

# 29l1.1  Use the earlier one-site-per-gene population unchanged ----
# Select the gene cohort before considering either of the new mark
# responses. A failed row or a repeated gene would change the estimand.
annotation <- fread(file.path(incoming,"timing_genes.tsv.gz"))
if (nzchar(panel_path)) {
  # Recreate the roster directly from the expressed 29c06 records.
  # Only identities and their order enter this new four-arm model.
  expression_set <- annotation[expressed==TRUE,.(landmark,id10)]
  write_precise(annotation,file.path(out,"timing_genes.tsv.gz"))
} else {
  fixed <- fread(file.path(incoming,"timing_gene_weights.tsv.gz"))
  expression_set <- fixed[contrast=="expressed"]
}
assigned <- annotation[match(expression_set$landmark,landmark)]
index <- match(assigned$landmark,d$landmark)
unmatched <- expression_set[!annotation,on="landmark"]
if (nrow(unmatched) || anyNA(index)) {
  print(head(unmatched))
  print(head(assigned[is.na(index)]))
  stop("Gene site missing from the candidate set")
}
stopifnot(!anyDuplicated(assigned$ensembl),!anyDuplicated(assigned$id10),
       all(assigned$baseMean>=100),all(assigned$id10==expression_set$id10),
       all(d$center[index]==assigned$center),all(d$chrom[index]==assigned$chrom))
genes <- assigned[,.(landmark,ensembl,id10,name,length,pos,log2_adult_genotype,log2_early_genotype)]
print(genes[1L])

# 29l1.2  Use only three control RNA pools in baseline matching ----
# Hold out the same four replicate numbers from each genotype. Their
# paired differences serve as a subsequent readout of the selection.
rna_key <- fread(file.path(rna,"public_rnaseq_biology.tsv"))
names <- paste0("RNAseqLate",rep(c("Ctrl","Mut"),each=7L),1:7)
adult <- rna_key[match(names,public_name)]
rna_values <- fread(file.path(rna,"salmon_joint_unadjusted_normalized_counts.tsv"))
selected <- match(genes$id10,rna_values$gene_id)
stopifnot(!anyNA(selected),all(adult$public_name==names),!anyDuplicated(adult$accession),
          identical(adult$condition,rep(c("ctrl","mut"),each=7L)))
expression <- log2(as.matrix(rna_values[selected,adult$accession,with=FALSE])+.5)
stopifnot(all(is.finite(expression)))
genes[,gene_control:=rowMeans(expression[,design,drop=FALSE])]
readouts <- copy(follow[index])
readouts[,held_gene_ctrl:=rowMeans(expression[,reserved,drop=FALSE])]
readouts[,held_gene_RNA:=rowMeans(expression[,reserved+7L]-expression[,reserved])]
readouts[,joint_gene_RNA:=genes$log2_adult_genotype]
write_precise(genes,file.path(out,"methyl_disjoint_genes.tsv"))
write_precise(adult,file.path(out,"adult_rna_key.tsv"))
write_precise(cbind(genes[,.(landmark,id10)],as.data.table(expression)),file.path(out,"gene_signal.tsv.gz"))

# 29l1.3  Separate covariates from the promoter and RNA readouts ----
# Baseline values for the two marks depend on the rotation. They must
# be filled from the assigned control libraries on every iteration.
common <- c("ub_c","ub_d","Fold","Conc_ctrl","n_ub_c","n_ub_d","ac_c","ac_d","n_ac_c","n_ac_d",
           "atac_c","lnwidth","gc","lnref","hidden","lntss","protein_body","cgi",
           "baseline_k","initial_rna","window_ctrl","baseline_m")
gene_common <- c("ub_c","ub_d","ac_c","ac_d","atac_c","hidden","gc","lnref","baseline_k",
                 "baseline_m","gene_control","gene_pos","ln_gene_length")
features <- setdiff(common,c("baseline_k","baseline_m"))
sites <- d[,c("landmark","chrom","center",features),with=FALSE]
gene_sites <- copy(sites[index])
gene_sites[,`:=`(gene_control=genes$gene_control,gene_pos=genes$pos,ln_gene_length=log(genes$length))]
stopifnot(identical(gene_sites$landmark,genes$landmark))
whole <- list(d=sites,m=signals$m,k=signals$k,follow=follow,common=common,arms=arms)
gene_panel <- list(d=gene_sites,m=signals$m[index,,,drop=FALSE],k=signals$k[index,,,drop=FALSE],
                  follow=readouts,common=gene_common,arms=arms)
saveRDS(whole,file.path(out,"main.rds"))
saveRDS(gene_panel,file.path(out,"genes.rds"))
for (side in c("A","B")) {
  initial <- if (side=="A") 1:2 else 3:4
  held <- setdiff(1:4,initial)
  extra <- list(d=copy(sites),m=signals$m,k=signals$k,follow=copy(follow),
                common=c(common,"early_initial","adult_initial"),arms=arms)
  for (age in c("early","adult")) {
    profile <- signals[[paste0(age,"_log")]]
    extra$d[,(paste0(age,"_initial")):=rowMeans(profile[,1L,initial])]
    extra$follow[,(paste0(age,"_reserved")):=rowMeans(profile[,1L,held])]
  }
  saveRDS(extra,file.path(out,paste0("control_",side,".rds")))
}

# 29l1.4  Split by age for me1 and sex for K36, without reuse ----
# Pick one P63 and one P78 pair for the me1 decision, then interchange
# baseline and validation roles in the two remaining pairs. Each K36
# role receives a male and a female pair. Index 4 stays eligible.
splits <- CJ(first=1:2,second=3:4,swap=0:1)
splits[,split:=.I-1L]
splits[,choose_m:=paste(first,second,sep=",")]
for (i in seq_len(nrow(splits))) {
  available <- setdiff(1:4,c(splits$first[i],splits$second[i]))
  splits[i,`:=`(baseline_m_id=available[swap+1L],verify_m=available[2L-swap])]
}
role_orders <- function(ids) {
  d <- CJ(select=ids,base=ids,verify=ids)
  d[select!=base & select!=verify & base!=verify]
}
male <- role_orders(1:3)
female <- role_orders(4:6)
pairs <- CJ(i=1:6,j=1:6)
pairs[,fold:=.I-1L]
pairs[,choose_k:=paste(male$select[i],female$select[j],sep=",")]
pairs[,baseline_k_ids:=paste(male$base[i],female$base[j],sep=",")]
pairs[,verify_k:=paste(male$verify[i],female$verify[j],sep=",")]
plan <- CJ(split=splits$split,fold=pairs$fold)
plan <- merge(plan,splits[,.(split,choose_m,baseline_m_id,verify_m)],by="split")
plan <- merge(plan,pairs[,.(fold,choose_k,baseline_k_ids,verify_k)],by="fold")
setorder(plan,split,fold)
stopifnot(nrow(plan)==288L,!anyDuplicated(plan,by=c("split","fold")))
print(head(plan))
write_precise(plan,file.path(out,"plan.tsv"))
cat(nrow(genes),"genes and",nrow(plan),"weighting assignments. Saved",out,"\n")
