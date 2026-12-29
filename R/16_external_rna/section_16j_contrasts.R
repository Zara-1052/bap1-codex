# 16_external_rna/section_16j_contrasts.R
# Which physical libraries belong in each comparison, and which are shared?
# Unit    A physical library in a named two-group contrast
# Inputs  16a manifests, 16c run availability, 16e sample matches and 16i mixture ranks
# Outputs 16_external_rna/stages/*/public_contrast_membership.tsv, tables/shared_controls.tsv
# From research/R in cleave run   Rscript 16_external_rna/section_16j_contrasts.R

suppressPackageStartupMessages(library(dplyr))
out <- "16_external_rna/tables"
stages <- "16_external_rna/stages"
manifest <- bind_rows(lapply(c("sample_manifest.tsv","sample_manifest_background.tsv"),
                function(name) read.delim(file.path(out,name),quote = "",check.names = FALSE)))
fans_controls <- filter(manifest,assay == "FANS",condition == "ctrl")
control_ids <- fans_controls$run_accession
slc <- filter(manifest,assay == "FANS",condition == "slc8a1")$run_accession
winners <- read.delim(file.path(out,"control_panel_ranks.tsv")) %>% filter(size == 6L,rank == 1L)
runs <- function(x) strsplit(x,";",fixed = TRUE)[[1]]
stopifnot(!anyDuplicated(manifest$run_accession),length(control_ids) == 12L,length(slc) == 2L)

# 16j.1  A shared control is a single physical sample
# Use the broader all-gene fingerprint from whole-body FANS or exon TRAP.
# For FANS require agreement between the two measurements on the full list.
panel_match <- function(stage,panel_name) {
  path <- file.path(stages,stage)
  exons <- read.delim(file.path(path,"published_fingerprint_summary.tsv")) %>%
    filter(panel == panel_name)
  bodies <- read.delim(file.path(path,"published_fingerprint_summary_body.tsv")) %>%
    filter(panel == panel_name)
  chosen <- if (panel_name == "brd4") exons else bodies
  main <- filter(chosen,selection == "all_genes")
  stopifnot(nrow(main) == 1L)
  control <- runs(main$controls)
  knockdown <- runs(main$treated)
  if (panel_name != "brd4") {
    stopifnot(setequal(control,runs(exons$controls[exons$selection == "all_genes"])))
  }
  provisional <- !as.logical(main$all_controls_complete)
  stopifnot(!provisional || (panel_name == "etv1" && stage == "fans_provisional"))
  reason <- if (panel_name == "brd4") "published logCPM sample fingerprint (exon)" else
    "published logCPM sample fingerprint (body)"
  # Two smaller Top1/Top2b fingerprint panels favor alternative mixtures.
  # Accept a primary set only when both independent pooled ratios, both
  # measurements, both normalizations and all gene restrictions agree.
  disagree <- !vapply(chosen$controls,function(x) setequal(runs(x),control),logical(1))
  alternative <- character()
  if (any(disagree)) {
    print(chosen[disagree,c("selection","n_genes","controls")])
    stopifnot(panel_name == "top1_2b",!provisional,nrow(winners) == 80L,
              all(vapply(winners$controls,function(x) setequal(runs(x),control),logical(1))))
    reason <- paste(reason,"all 80 genome-wide pooled-coverage comparisons select the same six raw controls",sep = "; ")
    alternative <- runs(chosen$controls[chosen$selection == "single_reported_tx"])
  }
  stopifnot(length(control) == if (panel_name == "brd4") 7L else 6L,
            length(knockdown) == if (panel_name == "brd4") 11L else 6L)
  list(control = control,knockdown = knockdown,reason = reason,alternative = alternative)
}
etv1 <- panel_match("fans_confirmed","etv1")
top <- panel_match("fans_confirmed","top1_2b")
shared <- fans_controls %>% transmute(run_accession,rep,Etv1 = run_accession %in% etv1$control,
                                     Top1_Top2b = run_accession %in% top$control)
print(shared)
readr::write_tsv(shared,file.path(out,"shared_controls.tsv"))

# 16j.2  Keep the source label and the role in this contrast side by side
# Within one model each accession can contribute once. In the direct control
# comparison the perturbed arm also consists of controls.
contrast <- function(label,control,kd,reason) {
  stopifnot(length(control) >= 2L,length(kd) >= 2L,!anyDuplicated(c(control,kd)))
  members <- data.frame(contrast = label,condition = rep(c("control","perturbed"),c(length(control),length(kd))),
                        run_accession = c(control,kd))
  original <- manifest %>% transmute(run_accession,original_assay = assay,original_condition = condition,rep)
  left_join(members,original,by = "run_accession",relationship = "one-to-one") %>% mutate(reason = reason)
}
save_contrasts <- function(membership,stage) {
  completed <- read.delim(file.path(stages,stage,"public_alignment_qc.tsv"))
  stopifnot(!anyDuplicated(membership[c("contrast","run_accession")]),
            all(membership$run_accession %in% completed$run_accession))
  print(table(membership$contrast,membership$condition))
  readr::write_tsv(membership,file.path(stages,stage,"public_contrast_membership.tsv"))
}

# 16j.3  Preserve the original two-per-group implementation check and
# provisional Etv1 fit. Neither represents a second independent experiment.
initial <- filter(manifest,assay == "FANS",condition %in% c("ctrl","etv1"),rep <= 2L)
smoke <- transmute(initial,contrast = "etv1_provisional",
                   condition = ifelse(condition == "ctrl","control","perturbed"),run_accession)
save_contrasts(smoke,"implementation_check")
early <- panel_match("fans_provisional","etv1")
provisional <- contrast("etv1_provisional",early$control,early$knockdown,early$reason)
save_contrasts(provisional,"fans_provisional")

# 16j.4  Confirm FANS membership and preserve the alternative control choices
# Slc8a1 has only two knockdowns. Its exact control set was never identified.
# Remove shared controls from both arms of the control-only comparison.
primary_fans <- bind_rows(
  contrast("etv1",etv1$control,etv1$knockdown,etv1$reason),
  contrast("etv1_all12",control_ids,etv1$knockdown,"all twelve public FANS controls sensitivity"),
  contrast("top1_2b",top$control,top$knockdown,top$reason),
  contrast("top1_2b_all12",control_ids,top$knockdown,"all twelve public FANS controls sensitivity"),
  contrast("top1_2b_alt_fingerprint",top$alternative,top$knockdown,
           "alternative smaller single-reported-transcript fingerprint control subset"),
  contrast("top1_2b_metadata_last6",control_ids[fans_controls$rep >= 7L],top$knockdown,
           "metadata-numbered last six controls sensitivity"))
other_fans <- bind_rows(
  contrast("fans_top_ctrl_minus_etv1_ctrl",sort(setdiff(etv1$control,top$control),method = "radix"),
           sort(setdiff(top$control,etv1$control),method = "radix"),"control-set heterogeneity comparison"),
  contrast("slc8a1_all12",control_ids,slc,"all FANS controls, exact experiment control subset unconfirmed"))
before_slc <- bind_rows(primary_fans,filter(other_fans,contrast != "slc8a1_all12"))
readr::write_tsv(before_slc,file.path(out,"public_contrast_membership_pre_slc.tsv"))
save_contrasts(bind_rows(primary_fans,other_fans),"fans_confirmed")

# 16j.5  The completed TRAP experiment is Brd4, with distinct controls
# The CD1 and background series were inventoried but have no retained
# complete runs. Keep the planned contrasts separate from actual fits.
brd4 <- panel_match("TRAP_KD","brd4")
core <- bind_rows(primary_fans,contrast("brd4",brd4$control,brd4$knockdown,brd4$reason),other_fans)
save_contrasts(core,"TRAP_KD")
cd1 <- filter(manifest,assay == "TRAP_CD1")
background <- filter(manifest,assay == "TRAP_background")
day <- function(age) cd1$run_accession[cd1$condition == age]
ip <- function(age) background$run_accession[background$condition == paste0(age,"_nogfp_IP")]
input <- function(age) background$run_accession[background$condition == paste0(age,"_input") &
                                                 !background$electroporated_input]
planned <- bind_rows(
  contrast("trap_d8_vs_d4",day("d4"),day("d8"),"independent CD1 normal sync-TRAP development"),
  contrast("trap_d4_GFP_minus_noIVE_IP",ip("d4"),day("d4"),"normal GFP-IP enrichment relative to no-IVE IP"),
  contrast("trap_d8_GFP_minus_noIVE_IP",ip("d8"),day("d8"),"normal GFP-IP enrichment relative to no-IVE IP"),
  contrast("trap_total_d8_vs_d4",input("d4"),input("d8"),"normal non-electroporated cerebellum input"))
availability <- read.delim(file.path(out,"retained_alignments.tsv"))
planned <- left_join(planned,select(availability,run_accession,complete),by = "run_accession",relationship = "many-to-one")
print(count(planned,contrast,condition,complete))
readr::write_tsv(planned,file.path(out,"planned_trap_comparisons.tsv"))
cat("Saved library assignments under",stages,"\n")
