# 18_local_rna/section_18p_zero_radius.R
# Do DNA deficits persist after requiring no RNA across a wider neighborhood?
# Unit    A fixed summit or tile, pooled across all libraries and both RNA strands
# Inputs  18b,d summit selections and profiles, 18a,j tile context and pooled base totals
# Outputs 18_local_rna/tables/RNA_zero_radius.tsv and zero_radius_membership.rds
# From research/R in cleave run   Rscript 18_local_rna/section_18p_zero_radius.R

suppressPackageStartupMessages(library(dplyr))
source("18_local_rna/tile_groups.R")
source("18_local_rna/summit_groups.R")
source("18_local_rna/dna_contribution.R")
out <- "18_local_rna/tables"
x <- tile_panel(out)
tile_bp <- readRDS(file.path(out,"tile_base.rds"))
sites <- readRDS(file.path(out,"summit_sites.rds"))
groups <- summit_groups(readRDS(file.path(out,"membership.rds")),sites)
summit <- readRDS(file.path(out,"profiles.rds"))
stopifnot(identical(sites$site_id,dimnames(summit$base)[[1]]))

# 18p.1  Identify all-zero observations directly from the aligned bases
# The 250 bp bins divide every requested width exactly. Sum all libraries
# and strands before testing. A strand change cannot cancel a positive count.
empty_regions <- function(bp,bins,widths) {
  empty <- lapply(widths,function(width) {
    inside <- bins >= -width/2 & bins < width/2
    stopifnot(sum(inside)*250 == width)
    rowSums(bp[,inside,drop = FALSE]) == 0
  })
  names(empty) <- as.character(widths)
  stopifnot(all(apply(as.matrix(as.data.frame(empty)),1,function(z) !any(diff(as.integer(z)) > 0))))
  empty
}
tile_zero <- empty_regions(tile_bp,as.numeric(colnames(tile_bp)),c(500,1000,2000,4000))
summit_bp <- apply(summit$base,c(1,4),sum)
summit_zero <- empty_regions(summit_bp,summit$bins[,1],c(1000,2000,4000,10000))
saveRDS(list(tile = tile_zero,summit = summit_zero,tile_id = x$id,site_id = sites$site_id),
        file.path(out,"zero_radius_membership.rds"))

# 18p.2  Evaluate each width without changing the DNA reference set
# Intervals require both detected and undetected sites. Keep identical
# chromosome omissions for all four quantities within each comparison.
contribution_by_width <- function(chrom,y,idx,zeros) {
  results <- list()
  for (width in names(zeros)) {
    selected <- zeros[[width]][idx]
    if (!any(selected) || !any(!selected)) next
    effect <- chromosome_contribution(chrom,y,rep(1,length(idx)),selected)
    results[[width]] <- data.frame(width = as.integer(width),n = length(idx),n_zero = sum(selected),effect)
  }
  bind_rows(results)
}
results <- list()
subsets <- tile_subsets(x)[c("distal_outside_ring","distal_outside_ring_intergenic_2kb")]
for (fold in c("11","22")) {
  for (direction in c("gain","loss")) {
    state <- x[[paste0(direction,fold)]]
    for (subset in names(subsets)) {
      for (flag in c("both","neither")) {
        idx <- which(state & subsets[[subset]] & x[[paste0("flag_",flag)]])
        y <- x[[paste0("total_adult",fold)]][idx]
        measures <- contribution_by_width(x$chrom[idx],y,idx,tile_zero)
        if (nrow(measures)) results[[length(results)+1L]] <- data.frame(population = "tile",split = fold,
            direction,subset,group = flag,measures)
      }
    }
  }
}

# 18p.3  Repeat for RING1B summits through 10 kb
# These windows have different centers and a different early-only selection.
for (d in split(groups,list(groups$early,groups$late,groups$group),drop = TRUE)) {
  masks <- summit_subsets(d)[c("distal","distal_intergenic_2kb")]
  for (subset in names(masks)) {
    chosen <- d[masks[[subset]], ]
    measures <- contribution_by_width(chosen$chrom,chosen$DNA,chosen$index,summit_zero)
    if (nrow(measures)) results[[length(results)+1L]] <- data.frame(population = "summit",
       split = paste0(d$early[1],d$late[1]),direction = "early_only",subset,group = d$group[1],measures)
  }
}
radius <- bind_rows(results)
print(radius %>% filter(split == "11",metric == "signed_fraction",direction %in% c("gain","early_only"),
                        group %in% c("both","R_gain"),grepl("intergenic",subset)))
readr::write_tsv(radius,file.path(out,"RNA_zero_radius.tsv"),num_threads = 1)
cat("Saved",nrow(radius),"width-specific DNA comparisons to",out,"\n")
