# 49_four_dna/section_49b_four_populations.R
# Which active sites enter matched statements about central, flanking and distant DNA?
# Unit: one parent-panel locus and its eligible DNA regions.
# Inputs: 29l1–l2 groups, 29m1 keys, 48a/b DNA, 49a tiles and 10 RNA.
# The six-pair H3K36me3 sensitivity uses rebuilt or frozen Polycomb measurements.
# Outputs: 49_four_dna/tables/{main,genes}_design.rds, cohorts/*.rds, eligibility.tsv.gz
# Working directory: research/R
# Rscript 49_four_dna/section_49b_four_populations.R

suppressPackageStartupMessages(library(data.table))
source("49_four_dna/site_sets.R")
source("shared/formats.R")
tables <- Sys.getenv("BAP1_MATCHED_DIR","49_four_dna/tables")
folder <- file.path(tables,"cohorts")
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
poly <- Sys.getenv("BAP1_FOUR_GROUPS","29_polycomb/tables/four_groups/retained")
keys <- Sys.getenv("BAP1_METHYL_KEYS","29_polycomb/tables/methyl")
signals <- Sys.getenv("BAP1_FOUR_SIGNALS","../investigations/polycomb/results/rebalance")
rna <- Sys.getenv("BAP1_FOUR_RNA","10_rna/tables")
setDTthreads(1L)
measurements <- readRDS(file.path(Sys.getenv("BAP1_FOUR_REGIONS","48_inside_genes/tables"),"four_dna.rds"))
tile <- readRDS(file.path(tables,"tile.rds"))
# Preserve the recorded control and mutant order on a regenerated
# set of 18 signal arrays. The original storage format is a second route.
if (file.exists(file.path(signals,"four_input.rds"))) {
  raw <- readRDS(file.path(signals,"four_input.rds"))
  tri <- list(landmark=raw$sites$landmark,chrom=raw$sites$chrom,center=raw$sites$center,
              k36me3=raw$signals$k36me3)
  stopifnot(identical(dim(tri$k36me3),c(length(tri$landmark),2L,6L)))
  meta <- list(arms=four_arms,group_order=c("ctrl","mut"),
     common=readRDS(file.path(poly,"main.rds"))$common,
     within_u=c("selected_m","selected_m_sq"),within_k=c("selected_k","selected_k_sq"))
} else {
  tri <- read_npz(file.path(signals,"arrays.npz"),c("landmark","chrom","center","k36me3"))
  meta <- jsonlite::fromJSON(file.path(signals,"meta.json"))
}
plans <- fread(file.path(poly,"plan.tsv"),dec=".",colClasses=list(character=c("choose_m","choose_k",
                                                   "baseline_k_ids","verify_k")))
stopifnot(nrow(plans)==288L,!anyDuplicated(plans[,.(split,fold)]))
stopifnot(identical(meta$arms,four_arms),identical(meta$group_order,c("ctrl","mut")))

# 1. Keep three RNA libraries per genotype for the RNA-adjusted design
# and reserve the other four for evaluating that contrast. Verify the
# control reference before calculating the signed response.
genes <- fread(file.path(keys,"methyl_keys_genes.tsv"))
cohort <- fread(file.path(rna,"public_rnaseq_biology.tsv"))
raw <- fread(file.path(rna,"salmon_joint_unadjusted_normalized_counts.tsv"))
ordered <- paste0("RNAseqLate",rep(c("Ctrl","Mut"),each=7),1:7)
adult <- cohort[match(ordered,public_name)]
stopifnot(all(adult$public_name==ordered),all(adult$stage=="adult"),!anyDuplicated(raw$gene_id),
          all(adult$condition==rep(c("ctrl","mut"),each=7L)))
log_rna <- log2(as.matrix(raw[match(genes$id10,gene_id),adult$accession,with=FALSE])+.5)
training <- c(1L,2L,4L)
testing <- c(3L,5L,6L,7L)
stopifnot(all(is.finite(log_rna)),!length(intersect(training,testing)))
print(data.frame(sample=ordered,use=ifelse(rep(1:7,2) %in% training,"design","evaluate")))
saveRDS(list(samples=adult,values=log_rna,genes=genes$id10,training=training,testing=testing),
        file.path(tables,"gene_expression.rds"))

# 2. The histone cut uses all 4,752 landmarks or all 760 genes. The
# H3K36me3 terms are a separate sensitivity to transcriptional state.
reports <- list()
for (panel in c("main","genes")) {
  design <- readRDS(file.path(poly,paste0(panel,".rds")))
  roster <- fread(file.path(keys,paste0("methyl_keys_",panel,".tsv")),data.table=FALSE)
  stopifnot(identical(design$arms,four_arms),identical(design$d$landmark,roster$landmark),
            all(design$d$center==roster$center),all(design$d$chrom==roster$chrom))
  if (panel=="main") stopifnot(identical(design$common,meta$common))
  k <- match(roster$landmark,tri$landmark)
  stopifnot(all(tri$center[k]==roster$center),all(tri$chrom[k]==roster$chrom))
  m3 <- tri$k36me3[k,,,drop=FALSE]
  design$d$tri_c <- rowMeans(m3[,1, ])
  design$d$tri_d <- rowMeans(m3[,2, ]-m3[,1, ])
  design$d$tri_c_sq <- design$d$tri_c^2
  design$d$tri_d_sq <- design$d$tri_d^2
  if (panel=="genes") {
    stopifnot(identical(genes$landmark,roster$landmark),
          max(abs(design$d$gene_control-rowMeans(log_rna[,training])))<1e-10)
    design$d$training_rna <- rowMeans(log_rna[,training+7L]-log_rna[,training])
    design$d$held_rna <- rowMeans(log_rna[,testing+7L]-log_rna[,testing])
  } else design$d$held_rna <- design$follow$held_rna_broad
  plan <- fread(file.path(poly,paste0("methyl_disjoint_",panel,"_balance.tsv")),dec=".")
  for (field in names(plans)) stopifnot(all(plans[[field]]==plan[[field]]))
  design$plan <- plan[,c(names(plans),"threshold_m","threshold_k"),with=FALSE]
  design$within_u <- meta$within_u
  design$within_k <- meta$within_k
  saveRDS(design,file.path(tables,paste0(panel,"_design.rds")))

  # 3. The same site must support every region in the comparison.
  # Compare the two 22 kb isolation strata only after fixing those sites.
  for (name in names(regions_by_question)) {
    if (population(name)!=panel) next
    chosen <- select_regions(name,roster,measurements,tile)
    reports[[name]] <- data.frame(analysis=name,chosen$eligibility)
    saveRDS(chosen,file.path(folder,paste0(name,".rds")))
    cat(name,sum(chosen$included),"of",length(chosen$included),"sites retained\n")
  }
}
eligible <- rbindlist(reports,fill=TRUE)
fwrite(eligible,file.path(tables,"eligibility.tsv.gz"),sep="\t",na="NA")
print(eligible[analysis=="remote" & !included][1:4])
cat("Saved all eligibility flags and designs in",tables,"\n")
