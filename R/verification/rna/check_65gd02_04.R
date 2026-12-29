# Rscript verification/rna/check_65gd02_04.R in mariner_env from research/R.
source("verification/rna/release_checks.R")
assigned <- release_table("assignments.rds")
master <- release_table("master.rds")
profiles <- release_table("profiles.tsv")
joint <- release_table("joint.rds")
groups <- release_table("exclusive.tsv")
odds <- release_table("pairwise.tsv")
checks <- tails_p <- list()
for (label in c("feb","aug")) {
  f <- if (label=="feb") "feb_reannotated.tsv.gz" else "aug_annotated.tsv.gz"
  x <- read_gst(paste0("annotation_",label,".rds"))
  for (field in names(x)[vapply(x,is.factor,TRUE)]) x[[field]] <- as.character(x[[field]])
  ref <- read_source(assignments_folder,f)
  checks[[label]] <- release_check(paste(label,"full annotation"),x,ref)
}
common <- list(cg_coordination_interval_calls=read_panel_file("cg_coordination_interval_calls.tsv.gz"),
               cg_coordination_unique_symbols=read_panel_file("cg_coordination_unique_symbols.tsv.gz"),
               cg_multilocus_symbols=read_panel_file("cg_multilocus_symbols.tsv"))
keys <- c("chrom","start","end","gene")
for (id in names(joint)) {
  source <- file.path(assignments_folder,id)
  rows <- c(common,list(mecp2_gene_level_all_assigned=assigned[[id]],
          "59_quadrant_master_corrected"=master[[id]],
          "60_gst_profiles_corrected"=profiles[profiles$label==id,],
          "74_measured_gene_universe_corrected"=joint[[id]],
          "74_exclusive_overlap_corrected"=groups[groups$label==id,],
          "74_pairwise_associations_corrected"=odds[odds$label==id,]))
  for (name in names(rows)) {
    x <- rows[[name]]
    ref <- read_source(source,paste0(name,".tsv"))
    key <- if (startsWith(name,"cg_")) keys else if (name=="60_gst_profiles_corrected")
          c("definition","GST_group","mark") else if ("gene" %in% names(ref)) "gene" else NULL
    label <- paste(id,name)
    checks[[label]] <- release_check(label,x,ref,key)
  }
  file <- list.files(old_d,pattern=paste0("^handoff_",id,"_.*74_pairwise[.]tsv$"))
  stopifnot(length(file)==1L)
  ref <- read_source(old_d,file)
  checks[[id]] <- release_check(paste(id,"stored pairwise"),odds[odds$label==id,],ref)
  tails_p[[id]] <- tails(paste(id,"original Fisher p"),odds$p_value[odds$label==id],ref$p_value)
}
gene_names <- function(version) sort(joint[[version]]$gene)
expected <- intersect(gene_names("H1"),gene_names("H5"))
stopifnot(identical(gene_names("H4"),sort(expected)))
membership <- release_table("joint_membership.tsv.gz")
stopifnot(setequal(membership$gene[membership$common],expected))
finish_gst(checks,"d02_04")
finish_arrays(tails_p,"d02_04_tails")
