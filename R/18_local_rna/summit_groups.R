# 18_local_rna/summit_groups.R
# RNA-blind summit comparisons, shared across 18f–i and the figure.
# From research/R run   Rscript 18_local_rna/section_18f_summit_effects.R

summit_groups <- function(membership,sites) {
  index <- match(paste0("r",membership$row),sites$site_id)
  bad <- which(is.na(index) | membership$chrom != sites$chrom[index] | membership$center != sites$center[index])
  if (length(bad)) {print(membership[bad[1], ]);stop("Unmatched summit")}
  data.frame(membership,site_id = sites$site_id[index],index,
             sites[index,c("core_context","core_stratum","intronic_no_exon","intergenic_2kb","core_exonic")],
             check.names = FALSE,row.names = NULL)
}
summit_subsets <- function(d) {
  with(d,list(
    all = rep(TRUE,nrow(d)),
    distal = distal,
    distal_intergenic_core = distal & core_context == "none",
    distal_intergenic_2kb = distal & intergenic_2kb,
    distal_unique_intron = distal & intronic_no_exon,
    distal_single_strand = distal & core_context %in% c("plus","minus"),
    distal_no_exon = distal & !core_exonic,
    distal_visible = distal & visible_500 > .8,
    distal_k4_strict = distal & k4_strict,
    distal_joint = distal & joint,
    distal_k4_not_strict = distal & !k4_strict,
    proximal = !distal,
    near_tss = any_tss <= 500))
}

# Summarize normalized fragments or aligned base density across sites.
# Distinguish log of mean from mean log2(1+count). A focal log effect
# compares mean core density with mean density across the two flanks.
summit_means <- function(values,idx,scale,w = rep(1,length(idx)),cols = seq_along(scale)) {
  counts <- c("total_core","total_core2kb","total_flank","total_far","total_core_distinct",
              "plus_core","minus_core","sense","antisense","out","in")
  bases <- c("total_core_base","total_core2kb_base","total_flank_base","total_far_base",
             "plus_core_base","minus_core_base","plus_left_base","plus_right_base",
             "minus_left_base","minus_right_base","sense_base","antisense_base","out_base","in_base")
  summary <- list()
  for (name in c(counts,bases)) {
    x <- scaled(values[[name]][idx,cols,drop = FALSE],scale[cols])
    summary[[name]] <- weighted_libraries(x,w)
    summary[[paste0(name,"_logmean")]] <- log_positive(summary[[name]])
    if (name %in% counts) summary[[paste0(name,"_meanlog")]] <- weighted_libraries(log2(1+x),w)
  }
  s <- summary
  summary$focal_log <- log_positive(s$total_core_base/s$total_flank_base)
  summary$focal_diff <- s$total_core_base-s$total_flank_base
  summary$outward_log <- log_positive(s$out_base/s$in_base)
  summary$outward_diff <- s$out_base-s$in_base
  summary$plus_step_diff <- s$plus_right_base-s$plus_left_base
  summary$minus_step_diff <- s$minus_left_base-s$minus_right_base
  do.call(rbind,summary)
}
