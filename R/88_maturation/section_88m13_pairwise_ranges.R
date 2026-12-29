# 88_maturation/section_88m13_pairwise_ranges.R
# Is any single measured class sufficient to account for the shift relative to granule DNA?
# Unit: one comparison of a mature class to granule cells on its own paired support.
# Inputs: 88m01 arm weights and held-out library tags, 88m06 draws and 88m12 paired profiles.
# Outputs: tables/{cg,cac}_pairs.tsv, pairs_support.tsv and pairs_sums.tsv.gz by context.
# Working directory: research/R
# Rscript 88_maturation/section_88m13_pairwise_ranges.R

suppressPackageStartupMessages(library(dplyr))
source("88_maturation/reference_ranges.R")
panel <- load_mature("panel")
weights <- load_mature("weights") %>% filter(comparison=="raw_U")
ids <- read_mature("figure_ids")
draws <- load_mature("chromosome_draws")
terms <- c("d_core","d_mid","d_outer","d_core_outer","d_core_mid")

# 1. Within each paired population, compute two parallel changes.
# Laboratory = mutant minus control. Reference = other class minus
# granule. Preserve the float32 differences of the original windows.
pair_inputs <- function(d,roles) {
  x <- list()
  for (zone in names(bands)) {
    column <- function(name) d[[paste(zone,name,sep="_")]]
    x[[paste0(zone,"_lab")]] <- float32(column(roles["adult_M"])-column(roles["adult_C"]))
    x[[paste0(zone,"_ref")]] <- float32(column("other")-column("ref"))
  }
  as.matrix(as.data.frame(x))
}
spatial_differences <- function(mat) {
  y <- cbind(mat,mat[,1]-mat[,3],mat[,1]-mat[,2])
  colnames(y) <- terms
  y
}

# 2. Restrict weights separately for each class and require all three
# bands. The reference range can change sign by assignment. Allow
# the full magnitude separately before averaging across screens.
for (code in c("cg","cac")) {
  profiles <- load_mature(paste0(code,"_paired_sites"))
  support <- sums <- results <- list()
  for (name in sort(mature_cells[-1])) {
    eligible <- filter(profiles,coverage==name,core_n>0,mid_n>0,outer_n>0)
    lab <- ref <- list()
    for (sc in ids$assignment) {
      roles <- profile_labels(ids,sc,code)
      arms <- list()
      for (arm in c("KR","Ac")) {
        s <- weights[weights$assignment==sc & weights$group==arm & weights$row %in% eligible$row,]
        v <- eligible[match(s$row,eligible$row),]
        chrom <- panel$chr_n[match(s$row,panel$row)]
        measure <- pair_inputs(v,roles)
        origin <- chromosome_sums(measure,s$w,chrom)
        arms[[arm]] <- resampled_means(origin,draws)
        meta <- data.frame(code,source=name,assignment=sc,arm)
        support[[length(support)+1L]] <- data.frame(meta,n=nrow(s),mass=sum(s$w),
                                                     ess=sum(s$w)^2/sum(s$w^2))
        sums[[length(sums)+1L]] <- data.frame(meta[rep(1,19),],chrom=1:19,w=origin[,1],
                                               origin[,-1],row.names=NULL)
      }
      diff <- arms$Ac-arms$KR
      lab[[sc]] <- spatial_differences(diff[,c(1,3,5)])
      ref[[sc]] <- spatial_differences(diff[,c(2,4,6)])
    }
    measured <- Reduce(`+`,lab)/length(lab)
    shift <- Reduce(`+`,ref)/length(ref)
    allowed <- Reduce(`+`,lapply(ref,abs))/length(ref)
    quantities <- list(measured=measured,full_shift=shift,range=allowed,excess=abs(measured)-allowed)
    for (metric in names(quantities)) for (column in terms) {
      score <- quantities[[metric]][,column]
      results[[length(results)+1L]] <- data.frame(code,source=name,metric,contrast=column,bootstrap_summary(score))
    }
  }
  summary <- bind_rows(results)
  print(filter(summary,contrast=="d_core_outer",metric=="excess"))
  write_precise(bind_rows(support),file.path(mature_tables,paste0(code,"_pairs_support.tsv")))
  write_precise(bind_rows(sums),file.path(mature_tables,paste0(code,"_pairs_sums.tsv.gz")))
  write_precise(summary,file.path(mature_tables,paste0(code,"_pairs.tsv")))
  cat(code,nrow(summary),"paired changes and intervals in",mature_tables,"\n")
}
