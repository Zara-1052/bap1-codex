# Rscript verification/chromatin/check_22jm.R from research/R
# Every source count, class, locus and support decision must be exact.
# The means, coordinate-based weights and logs allow 2e-11 for double
# arithmetic. Positions and displayed per-date strings are compared literally.
source("verification/chromatin/compare_tables.R")
out <- "22_ubiquitin/tables"
target <- file.path(out,"sensitivity")
ref <- "../investigations/ub_composition/sensitivity/results"
compare_tables("22j_territory",file.path(out,"variant_territory.tsv"),file.path(ref,"counts/territory.tsv"),
               c("scheme","code"))
original <- rbindlist(lapply(Sys.glob(file.path(ref,"counts","*_SRR*.tsv.gz")),fread))
compare_tables("22j_counts",fread(file.path(target,"variant_counts.tsv.gz")),original,
               c("mapping","srr","variant","scheme","code"))
compare_tables("22j_receipts",file.path(target,"library_receipts.tsv"),file.path(ref,"library_receipts.tsv"),
               c("mapping","srr"))
for (type in c("filters","flank","fullmm10","expression","matched","distance")) {
  grouping <- if (type=="distance") c("exclusion","gene_set","distance") else c("setting","group")
  for (suffix in c("date_effects","summary")) {
    file <- paste0(type,"_",suffix,".tsv")
    key <- if (suffix=="summary") grouping else c(grouping,"date")
    fields <- if (suffix=="summary") c("mean_over_dates","sd_over_dates","min_date","max_date") else "log2_mut_ctrl"
    compare_tables(paste0("22_",type,"_",suffix),file.path(target,file),file.path(ref,file),key,fields,
                   atol=2e-11,rtol=2e-12)
  }
}
definitions <- list(
  filters_library_shares=c("variant","srr"),
  flank_territory=c("flank_bp","class"),
  fullmm10_library_shares_split=c("variant","srr","mapping"),
  fullmm10_territory="class",
  expression_territory=c("ranking","group"),
  distance_enrichment_by_genotype=c("exclusion","gene_set","date","genotype","distance"),
  distance_over50kb_aggregate=c("exclusion","gene_set","distance"),
  matched_notes="comparison",matched_territory_by_distance=c("class","distance"),
  far_check=c("distance","class_minus_quiet"))
for (label in names(definitions)) {
  file <- paste0(label,".tsv")
  a <- fread(file.path(target,file),na.strings=c("NA",""))
  b <- fread(file.path(ref,file),na.strings=c("NA",""))
  numeric <- setdiff(names(b)[vapply(b,is.numeric,logical(1))],
                     c(definitions[[label]],"n_dates_negative","bp","territory_bp","n_chrom_with_territory",
                       "readable_total","bp_full_labels","bp_hidden_by_lab_mask","bp_lab_readable","bp_lab_labels"))
  compare_tables(paste0("22_",label),a,b,definitions[[label]],numeric,atol=2e-11,rtol=2e-12)
}
cross <- fread(file.path(ref,"fullmm10_territory_crosstab_bp.tsv"))
setnames(cross,1L,"lab")
compare_tables("22j_territory_grid",file.path(target,"fullmm10_territory_crosstab_bp.tsv"),cross,"lab")
compare_tables("22m_far_counts",file.path(target,"far_check_counts.tsv.gz"),file.path(ref,"far_check_counts.tsv.gz"),
               c("srr","ch","code"))
# The original aggregate check compared the decoded primary sensitivity
# estimator with the separate whole-library count implementation.
primary <- fread(file.path(out,"historical/date_effects.tsv"))[mark=="H2AK119ubLate"]
readout <- fread(file.path(target,"filters_date_effects.tsv"))[setting=="q30_dedup"]
wide <- dcast(readout,date~group,value.var="log2_mut_ctrl")
columns <- setdiff(names(primary),c("mark","date","n_ctrl","n_mut"))
compare_tables("22j_decoded_primary",wide[,c("date",columns),with=FALSE],primary[,c("date",columns),with=FALSE],
               "date",columns,atol=1e-12)
