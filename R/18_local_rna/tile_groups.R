# 18_local_rna/tile_groups.R
# Site groups and library-level measurements for the four DNA screens.
# From research/R run   Rscript 18_local_rna/section_18k_tile_effects.R

# Preserve the order of the three compact inputs from 18a, j and e.
tile_panel <- function(out) {
  x <- as.data.frame(readRDS(file.path(out,"windows.rds")))
  context <- read.delim(file.path(out,"tile_context.tsv.gz"),na.strings = c("","NA"))
  stopifnot(identical(context$id,seq_len(nrow(x))-1L),all(context$start == x$start),
            all(context$end == x$end),identical(context$chrom,x$chrom))
  data.frame(x,context[setdiff(names(context),names(x))],row.names = NULL)
}
tile_subsets <- function(x) {
  with(x,list(all = rep(TRUE,nrow(x)),
    outside_ring_tested = !ring_tested,
    distal = distal,
    distal_outside_ring = distal & !ring_tested,
    distal_intergenic = distal & context == "intergenic",
    distal_intergenic_2kb = distal & all_body > 2000,
    distal_outside_ring_intergenic_2kb = distal & !ring_tested & all_body > 2000,
    distal_unique_intron = distal & context == "unique_intron",
    distal_outside_ring_unique_intron = distal & !ring_tested & context == "unique_intron",
    distal_nonrepeat_visible = distal & repeats > 250 & visible > 400,
    near_known_start = any_tss <= 500,
    not_distal = !distal))
}
tile_flags <- function(x) {
  with(x,list(both = flag_both,k4_alone = flag_k4_alone,ring_alone = flag_ring_alone,
              neither = flag_neither,all = rep(TRUE,nrow(x)),ac_loss = flag_ac_loss,no_ac_loss = !flag_ac_loss))
}

# Normalize each neighborhood or host to unit mass within its own group.
# An unassigned tile in gene_or_bin uses its 25 kb neighborhood instead.
group_weights <- function(x,idx,unit) {
  if (unit == "tile") return(rep(1,length(idx)))
  key <- x[[unit]][idx]
  number <- match(key,unique(key))
  counts <- tabulate(number)
  w <- 1/counts[number]
  stopifnot(abs(sum(w)-length(counts)) < 1e-9)
  w
}

# Each matrix row in the result is one outcome. Only 27 selected rows are
# displayed in the unweighted comparisons. Other rows underlie the ratios.
tile_metrics <- c("frag","frag_logmean","frag_meanlog","junction","junction_logmean","core500","core500_logmean",
  "core1000","core1000_logmean","flank","flank_logmean","focal_log","focal500_log","focal_diff",
  "outward_log","outward250_log","outward_diff","plus_step","minus_step",
  "host_frag","host_frag_logmean","host_frag_meanlog","anti_frag","anti_frag_logmean","anti_frag_meanlog",
  "anti_core1000_logmean","anti_focal_log")

tile_means <- function(values,idx,scale,w,cols = seq_along(scale)) {
  measurements <- c("frag","junction","core500","core1000","flank","plus_frag","minus_frag",
                    "outward","inward","outward250","inward250","host_frag","anti_frag","host_core500",
                    "anti_core500","host_core1000","anti_core1000","host_flank","anti_flank",
                    "plus_left500","plus_right500","minus_left500","minus_right500")
  summary <- list()
  for (key in measurements) {
    x <- scaled(values[[key]][idx,cols,drop = FALSE],scale[cols])
    summary[[key]] <- weighted_libraries(x,w)
    summary[[paste0(key,"_logmean")]] <- log_positive(summary[[key]])
    if (key %in% c("frag","junction","host_frag","anti_frag")) {
      summary[[paste0(key,"_meanlog")]] <- weighted_libraries(log2(1+x),w)
    }
  }
  s <- summary
  summary$focal_log <- log_positive(s$core1000/s$flank)
  summary$focal500_log <- log_positive(s$core500/s$flank)
  summary$focal_diff <- s$core1000-s$flank
  summary$outward_log <- log_positive(s$outward/s$inward)
  summary$outward250_log <- log_positive(s$outward250/s$inward250)
  summary$outward_diff <- s$outward-s$inward
  summary$plus_step <- s$plus_right500-s$plus_left500
  summary$minus_step <- s$minus_left500-s$minus_right500
  summary$anti_focal_log <- log_positive(s$anti_core1000/s$anti_flank)
  do.call(rbind,summary)
}

# Compare all chromatin classes at a fixed normal DNA direction and scale.
# Return library means for the primary setting and paired effects for all.
compare_tile_groups <- function(x,values,meta,designs) {
  flags <- tile_flags(x)
  subsets <- tile_subsets(x)
  comparisons <- list(c("both","neither"),c("both","k4_alone"),c("both","ring_alone"),
                      c("k4_alone","neither"),c("ring_alone","neither"),c("ac_loss","no_ac_loss"))

  effects <- libraries <- list()
  for (i in seq_len(nrow(designs))) {
    design <- designs[i, ]
    screen <- x[[paste0(design$direction,design$split)]] & subsets[[design$subset]]
    header <- means <- list()
    for (label in names(flags)) {
      idx <- which(screen & flags[[label]])
      if (!length(idx)) next
      w <- group_weights(x,idx,design$unit)
      series <- tile_means(values,idx,meta[[design$normalization]],w)[tile_metrics, ]
      means[[label]] <- series
      header[[label]] <- data.frame(design,flag = label,n = length(idx),
        n_neighborhood = n_distinct(x$neighborhood[idx]),n_genes = n_distinct(x$host_id[idx],na.rm = TRUE),
        effective_tiles = effective_sites(w),row.names = NULL)
      effects[[length(effects)+1L]] <- data.frame(header[[label]],paired_effects(series))
      if (design$unit == "tile" && design$normalization == "size_factor") {
        libraries[[length(libraries)+1L]] <- data.frame(header[[label]],library_values(series,meta$public_name))
      }
    }

    # Difference within each library before taking the paired mutant effect.
    for (comparison in comparisons) {
      if (!all(comparison %in% names(means))) next
      a <- comparison[1]
      b <- comparison[2]
      difference <- means[[a]]-means[[b]]
      info <- header[[a]]
      info$flag <- paste(a,b,sep = "_minus_")
      info$n_ref <- header[[b]]$n
      effects[[length(effects)+1L]] <- data.frame(info,paired_effects(difference))
    }
    if (i %% 16 == 0) cat(i,"of",nrow(designs),"analysis settings completed\n")
  }
  list(effects = bind_rows(effects),libraries = bind_rows(libraries))
}
