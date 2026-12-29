# From research/R in cleave run   Rscript verification/rna/check_requantified.R
# Compare the fresh adult and retained adult Salmon branches. Both use
# supplied early quantifications. This is a sensitivity analysis. Report
# every numerical change and every changed decision without tolerance.
suppressPackageStartupMessages(library(dplyr))
out <- "verification/rna/requantified"
fresh <- "10_rna/requantified"
old <- "10_rna/tables"
isoforms <- "12_splicing/tables"
read_tsv <- function(path) data.table::fread(path,nThread = 1,data.table = FALSE,na.strings = c("","NA"))
write_tsv <- function(d,path) readr::write_tsv(d,file.path(out,path),num_threads = 1)
call <- function(q) !is.na(q) & q < .05
change <- function(a,b) (!is.na(a) & !is.na(b) & a != b) | xor(is.na(a),is.na(b))

# 1. Check all score and abundance columns on the union of their row keys.
# Missing rows matter for normalized counts and input groups with no support.
numeric_changes <- function(a,b,keys,name) {
  id <- function(x) do.call(paste,c(x[keys],sep = "/"))
  aa <- id(a)
  bb <- id(b)
  stopifnot(!anyDuplicated(aa),!anyDuplicated(bb),identical(names(a),names(b)))
  universe <- union(aa,bb)
  i <- match(universe,aa)
  j <- match(universe,bb)
  summaries <- lapply(setdiff(names(a),keys),function(field) {
    x <- a[[field]][i]
    y <- b[[field]][j]
    both <- !is.na(x) & !is.na(y)
    numeric_values <- is.numeric(x) && is.numeric(y)
    delta <- if (numeric_values) abs(y-x) else rep(NA_real_,length(x))
    k <- if (any(!is.na(delta))) which.max(delta) else NA_integer_
    data.frame(file = name,field,n_source = length(aa),n_fresh = length(bb),retained_only = sum(is.na(j)),
      fresh_only = sum(is.na(i)),missing_change = sum(xor(is.na(x),is.na(y))),changed = sum(change(x,y)),
      rounded_change = if (numeric_values) sum(round(x[both]) != round(y[both])) else NA_integer_,
      largest_abs = delta[k],key = universe[k],retained = as.character(x[k]),fresh = as.character(y[k]))
  })
  bind_rows(summaries)
}

# 2. Record missing tests, signs, q decisions and interval endpoints for
# every changed call. Preserve all estimates for selected genes alongside.
measure_gene <- function(a,b,name) {
  invariant <- c("gene_id","gene_id_unversioned","gene_symbol","chrom","start","end","strand","biotype",
                 "gene_in_transcript_index")
  stopifnot(identical(a[invariant],b[invariant]))
  both <- a$in_model & b$in_model
  defined <- is.finite(a$log2FoldChange) & is.finite(b$log2FoldChange)
  old_call <- call(a$padj)
  new_call <- call(b$padj)
  old_direction <- sign(a$log2FoldChange)
  new_direction <- sign(b$log2FoldChange)
  sign_flip <- defined & old_direction != new_direction
  supported <- function(x) !is.na(x$ci95_low_log2) & (x$ci95_low_log2 > 0 | x$ci95_high_log2 < 0)
  old_interval <- supported(a)
  new_interval <- supported(b)
  old_large <- is.finite(a$log2FoldChange) & abs(a$log2FoldChange) > log2(1.5)
  new_large <- is.finite(b$log2FoldChange) & abs(b$log2FoldChange) > log2(1.5)
  summary <- data.frame(model = name,old_eligible = sum(a$in_model),new_eligible = sum(b$in_model),
    eligible_lost = sum(a$in_model & !b$in_model),eligible_gained = sum(!a$in_model & b$in_model),
    finite_both = sum(defined),old_q_available = sum(!is.na(a$padj)),new_q_available = sum(!is.na(b$padj)),
    unrounded_lfc_changed = sum(change(a$log2FoldChange,b$log2FoldChange) & defined),
    median_abs_lfc = median(abs(a$log2FoldChange[defined]-b$log2FoldChange[defined])),
    largest_abs_lfc = max(abs(a$log2FoldChange[defined]-b$log2FoldChange[defined])),
    reversed = sum(sign_flip),reversed_either_q05 = sum(sign_flip & (old_call | new_call)),
    old_q05 = sum(old_call),new_q05 = sum(new_call),lost_q05 = sum(old_call & !new_call),
    gained_q05 = sum(!old_call & new_call),changed_q_missing = sum(xor(is.na(a$padj),is.na(b$padj))),
    changed_95_interval_excludes_zero = sum(old_interval != new_interval),changed_abs_1_5 = sum(old_large != new_large))
  details <- data.frame(model = name,gene_id = a$gene_id,symbol = a$gene_symbol,
     retained_eligible = a$in_model,fresh_eligible = b$in_model,retained_effect = a$log2FoldChange,
     fresh_effect = b$log2FoldChange,retained_low = a$ci95_low_log2,retained_high = a$ci95_high_log2,
     fresh_low = b$ci95_low_log2,fresh_high = b$ci95_high_log2,retained_q = a$padj,fresh_q = b$padj,
     sign_change = sign_flip,decision_changed = old_call != new_call,interval_changed = old_interval != new_interval,
     magnitude_changed = old_large != new_large)
  changed <- which(a$in_model != b$in_model | sign_flip | old_call != new_call |
                   old_interval != new_interval | old_large != new_large | xor(is.na(a$padj),is.na(b$padj)))
  candidates <- c("Dnmt1","Dnmt3a","Dnmt3b","Tet1","Tet2","Tet3","Slc2a3","Gclm","Bap1","Eomes","Brd4","Etv1")
  list(summary = summary,changes = details[changed, ],candidates = details[details$symbol %in% candidates, ])
}
all_numeric <- models <- list()
for (file in list.files(file.path(fresh,"models"),pattern = "\\.tsv$")) {
  a <- read_tsv(file.path(old,file))
  b <- read_tsv(file.path(fresh,"models",file))
  if (endsWith(file,"_design.tsv")) {
    stopifnot(identical(a,b))
    cat(file,"unchanged design\n")
  } else {
    keys <- if ("group" %in% names(a)) c("gene_id","group") else "gene_id"
    all_numeric[[file]] <- numeric_changes(a,b,keys,file)
    if ("in_model" %in% names(a) && !"group" %in% names(a)) models[[file]] <- measure_gene(a,b,file)
  }
}
summary <- bind_rows(lapply(models,"[[","summary"))
print(select(summary,model,old_q05,new_q05,lost_q05,gained_q05,reversed_either_q05))
write_tsv(summary,"model_changes.tsv")
write_tsv(bind_rows(lapply(models,"[[","changes")),"gene_decisions.tsv.gz")
write_tsv(bind_rows(lapply(models,"[[","candidates")),"gene_candidates.tsv")

# 3. Distinguish the separate P12 quantification from the 24-run import.
# No adult change should propagate to a separately imported early cohort.
for (file in list.files(file.path(fresh,"isoforms"),pattern = "\\.tsv$")) {
  a <- read_tsv(file.path(isoforms,file))
  b <- read_tsv(file.path(fresh,"isoforms",file))
  keys <- if (endsWith(file,"_group_results.tsv")) c("feature","stage","model") else
    if ("transcript_id" %in% names(a)) "transcript_id" else if ("accession" %in% names(a)) "accession" else
    if ("contrast" %in% names(a)) "contrast" else "feature"
  all_numeric[[file]] <- numeric_changes(a,b,keys,file)
  if (endsWith(file,"_group_results.tsv") || "contrast" %in% names(a)) {
    stopifnot(identical(a[keys],b[keys]))
    columns <- setdiff(names(a),keys)
    names(a)[match(columns,names(a))] <- paste0("retained_",columns)
    names(b)[match(columns,names(b))] <- paste0("fresh_",columns)
    combined <- inner_join(a,b,by = keys,relationship = "one-to-one")
    write_tsv(combined,paste0("paired_",file))
  }
}
observed <- bind_rows(all_numeric)
write_tsv(observed,"field_changes.tsv")
separate_early <- startsWith(observed$file,"salmon_p12_") & !startsWith(observed$file,"salmon_p12_all_import")
stopifnot(all(observed$changed[separate_early] == 0L))
cat(nrow(observed),"fields checked,",nrow(summary),"gene-level models. Separate early imports unchanged.\n")
