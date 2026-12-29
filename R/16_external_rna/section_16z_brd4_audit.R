# 16_external_rna/section_16z_brd4_audit.R
# Why did a separate audit recover a different Brd4 partial correlation and fewer genes?
# Unit    An M10 coding gene with either three external estimates or Brd4 alone
# Inputs  14f Bap1 effects, 16h pooled normal TRAP, 16k Brd4 estimates, 16o joint genes
# Outputs 16_external_rna/audit/perturbation*, adjustment_*.tsv and membership tables
# From research/R in cleave run   Rscript 16_external_rna/section_16z_brd4_audit.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/public_models.R")
source("16_external_rna/gene_adjustment.R")
out <- "16_external_rna/audit"
dir.create(out,recursive = TRUE,showWarnings = FALSE)
joint <- data.table::fread("16_external_rna/stages/TRAP_KD/full_exon_joint_gene_effects.tsv.gz",
                          data.table = FALSE,nThread = 1,na.strings = c("","NA"))
bap <- data.table::fread("14_perturbations/tables/bap1_effects.tsv.gz",data.table = FALSE,nThread = 1,na.strings = c("","NA"))
brd4 <- public_matrix("exon","brd4")
normal <- data.table::fread("16_external_rna/tables/coverage_trap_normal_d8_vs_d4.tsv.gz",
    data.table = FALSE,nThread = 1,na.strings = c("","NA")) %>%
  transmute(gid = gene_id_unversioned,normalTRAP_baseline = ctrl_exon_union,normalTRAP_exon = lfc_exon_union_pc1_median_centered)
external <- c("etv1_baseline","top1_2b_baseline","brd4_baseline")
context <- c(normal_terms,specificity_terms)
responses <- c("bap1","brd4","etv1","top1_2b")

# 16z.1  Recreate the audit's three-perturbation population
# Keep the distribution for each baseline before repeating the eligibility
# filters. The stored gene table is already conditional on all three panels.
describe <- function(x) {
  c(count = length(x),mean = mean(x),std = sd(x),min = min(x),quantile(x,c(.25,.5,.75)),max = max(x))
}
descriptive <- as.data.frame(lapply(joint[c("baseline","brd4_baseline","etv1_baseline","top1_2b_baseline")],describe))
descriptive$statistic <- rownames(descriptive)
print(descriptive)
print(count(joint,stage,biotype))
print(sort(unique(joint$chrom[joint$stage == "adult"]),method = "radix"))
readr::write_tsv(descriptive,file.path(out,"baseline_summary.tsv"),num_threads = 1)
eligible <- joint$chrom %in% paste0("chr",1:19) & joint$biotype == "protein_coding" &
            joint$baseline >= 10 & rowSums(joint[external] >= 1) == 3L & complete.cases(joint[c(context,responses)])
common <- joint[eligible, ]
excluded <- joint[!eligible, ]
stopifnot(!anyDuplicated(common[c("stage","gid")]))
print(count(common,stage))

# 16z.2  Use continuous log baselines as inferred in the audit
# Fit both signatures against each identical design and correlate their
# residuals across genes. The effects are signed mutant minus control.
correlations <- function(d,design) {
  outcome <- as.matrix(d[responses])
  residual <- qr.resid(qr(design),outcome)
  r <- cor(residual[,1],residual[,2:4])[1, ]
  data.frame(r_brd4 = unname(r[1]),r_etv1 = unname(r[2]),r_top = unname(r[3]),diff_brd4_etv1 = unname(r[1]-r[2]))
}
audit <- decisions <- list()
for (age in c("adult","adult_salmon","p12")) {
  d <- common[common$stage == age, ]
  design <- cbind(intercept = 1,log(as.matrix(d[c("length","baseline",external)])),as.matrix(d[context]))
  associations <- correlations(d,design)
  loss <- d$brd4 <= -.585
  significant <- d$brd4_q < .01 & d$brd4 < 0
  down <- d$q < .05 & d$bap1 < 0
  decisions[[age]] <- data.frame(d[c("stage","gid","bap1","brd4")],loss,significant,down)
  audit[[age]] <- data.frame(stage = age,n = nrow(d),associations,n_brd4_le = sum(loss),
     bap1_neg = sum(d$bap1[loss] < 0),bap1_pos = sum(d$bap1[loss] > 0),
     bap1_le_m025 = sum(d$bap1[loss] <= -.25),mean_bap1 = mean(d$bap1[loss]),median_bap1 = median(d$bap1[loss]),
     brd4_loss_sig = sum(significant),bap1_down_in_sig = sum(significant & down),
     background = sum(!significant),bap1_down_in_bg = sum(!significant & down))
}
print(bind_rows(audit))
readr::write_tsv(bind_rows(audit),file.path(out,"perturbation_L1.tsv"),num_threads = 1)
readr::write_tsv(bind_rows(decisions),file.path(out,"common_membership.tsv.gz"),num_threads = 1)

# 16z.3  Test direction and enrichment in the Brd4-only population
# Keep Bap1 q values here because they define the downregulated set.
# The follow-up comparator also excludes significant Brd4 gains.
differences <- joint %>% filter(stage %in% c("adult","adult_salmon")) %>%
  inner_join(bap %>% filter(stage == "adult") %>% select(gid,laboratory = bap1),
             by = "gid",relationship = "many-to-one") %>%
  group_by(stage) %>% summarise(n = n(),max_abs = max(abs(bap1-laboratory),na.rm = TRUE),.groups = "drop")
print(differences)
readr::write_tsv(differences,file.path(out,"bap1_source.tsv"),num_threads = 1)
laboratory <- bap %>% filter(stage %in% c("adult","p12"),chrom %in% paste0("chr",1:19),
                            biotype == "protein_coding",baseline >= 10,!is.na(bap1),!is.na(q))
expressed <- brd4 %>% filter(control_CPM >= 1) %>% select(gid,logFC,FDR)
unavailable <- anti_join(laboratory,expressed,by = "gid")
matched <- laboratory %>% inner_join(expressed,by = "gid",relationship = "many-to-one") %>%
   mutate(loss = logFC <= -.585,gain = logFC >= .585,significant = FDR < .01 & logFC < 0,
          background = !significant & !(FDR < .01 & logFC > 0),down = q < .05 & bap1 < 0) %>%
   left_join(common %>% transmute(stage,gid,all_three = TRUE),by = c("stage","gid"),relationship = "one-to-one") %>%
   mutate(all_three = coalesce(all_three,FALSE))
population <- matched %>% group_by(stage) %>%
   summarise(population = n(),n_loss = sum(loss),loss_bap1_neg = sum(bap1[loss] < 0),
      loss_mean = mean(bap1[loss]),loss_median = median(bap1[loss]),n_gain = sum(gain),gain_mean = mean(bap1[gain]),
      fdr01_loss = sum(significant),fdr01_loss_bap1_down = sum(significant & down),
      background_bap1_down = sum(background & down),background = sum(background),.groups = "drop")
print(population)
print(count(matched,stage,all_three,loss))
readr::write_tsv(matched,file.path(out,"brd4_membership.tsv.gz"),num_threads = 1)
readr::write_tsv(unavailable,file.path(out,"no_brd4.tsv.gz"),num_threads = 1)
readr::write_tsv(population,file.path(out,"perturbation_brd4_population.tsv"),num_threads = 1)

# 16z.4  Vary the adjustment without changing any genes
# The first five variants were exploratory attempts after seeing a mismatch.
# Then restore the actual study terms. Its context-only model already
# includes the pooled TRAP control baseline. The last model also includes
# the normal day 8 versus 4 TRAP change.
adult <- joint %>% filter(stage == "adult") %>% filter(if_all(all_of(c(context,responses)),is.finite))
d <- adult %>% left_join(normal,by = "gid",relationship = "one-to-one")
stopifnot(all(d$normalTRAP_baseline >= 1),all(is.finite(d$normalTRAP_exon)),identical(d$gid,common$gid[common$stage == "adult"]))
state <- as.matrix(d[context])
starting <- as.matrix(d[c("baseline",external)])
span <- cbind(intercept = 1,log_length = log(d$length))
designs <- list(ln_all = cbind(span,log(starting),state),
  log2_plus_one = cbind(span,log2(1+starting),state),
  no_top1 = cbind(span,log(starting[,c(1,2,4)]),state),
  no_brd4 = cbind(span,log(starting[,1:3]),state),
  no_etv1_top = cbind(span,log(starting[,c(1,4)]),state),
  joint_deciles = cbind(baseline_design(d,external),state),
  normal_specificity = cbind(baseline_design(d,c(external,"normalTRAP_baseline")),state))
designs$plus_pooled_normal_TRAP <- cbind(designs$normal_specificity,normalTRAP_exon = d$normalTRAP_exon)
versions <- bind_rows(lapply(names(designs),function(name) {
  z <- designs[[name]]
  data.frame(model = name,n = nrow(z),n_terms = ncol(z),rank = qr(z)$rank,correlations(d,z))
}))
print(versions)
saveRDS(list(gid = d$gid,designs = designs),file.path(out,"adjustment_designs.rds"))
readr::write_tsv(versions,file.path(out,"adjustment_versions.tsv"),num_threads = 1)
cat("Saved both populations and",nrow(versions),"adjustment specifications to",out,"\n")
