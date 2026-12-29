# 29_visibility/section_29v14_separate_levels.R
# Do the two marks coincide at baseline and have the same pattern of genotype changes?
# Unit    one summit or one retained internal block, centered within its gene only for blocks
# Inputs  29v13 location set and two-reference draws, 29l0 K36 and H3K27me3 measurements, 29c15 measurements
# Outputs 29_visibility/tables/ k36_visibility_levels.tsv.gz and level_profiles.rds
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v14_separate_levels.R

library(data.table)
setDTthreads(1L)
source("29_visibility/within_levels.R")
input <- readRDS("29_polycomb/tables/connected/four_input.rds")
blocks <- readRDS("29_coding/tables/profiles_initial_map30.rds")
paired <- readRDS(file.path(out,"level_input.rds"))
areas <- paired$areas
samples <- paired$samples
use <- paired$use

# 29v14.1  Compare the original measurements with the remapped profiles ----
# Keep the six control and six mutant K36 values fixed. In the
# original H3K27me3 experiment there are four libraries per group.
# Internal-block rates use the raw coverage with a 0.025 offset,
# distinct from adding a half fragment before normalizing.
flatten <- function(x) cbind(x[,1L,],x[,2L,])
stopifnot(identical(areas[population=="exact",key],input$signals$landmark),
          identical(areas[population=="gene_interior",id],blocks$blocks$id[use]))
k36 <- rbind(flatten(input$signals$k),blocks$logs$k36[use,])
k27 <- rbind(flatten(input$signals$adult_log),historical_log(blocks$signal$adult[use,]+.025))
series <- list(original=k27)
for (ref in mask_labels) {
  y <- do.call(cbind,lapply(paired$counts,function(z)z$observed[[ref]]))
  series[[ref]] <- level_scale(y,samples[[ref]],areas)
}
print(head(cbind(areas[,.(key,bp)],k36_ctrl1=k36[,1],original=k27[,1],
                 hard=series$hard[,1],full=series$full[,1])))

# 29v14.2  Scale each technical draw to the depth it retained ----
trials <- ncol(paired$counts[[1L]]$thin)
for (j in seq_len(trials)) {
  counts <- do.call(cbind,lapply(paired$counts,function(z)z$thin[,j]))
  series[[paste0("draw_",j-1L)]] <- level_scale(counts,samples$hard,areas)
}

# 29v14.3  Separate levels from genotype differences before ranking ----
# For gene interiors subtract the gene mean within each condition.
# A whole-gene shift then contributes no positional association.
# A positive association of levels need not imply a positive
# association of changes.
levels <- profiles <- list()
for (type in c("exact","gene_interior")) {
  i <- which(areas$population==type)
  d <- areas[i]
  id <- if (type=="exact") NULL else d$id
  x <- condition_levels(k36[i,],id)
  y <- lapply(series,function(m)condition_levels(m[i,],id))
  fields <- c("key","chrom","start","end","bp","hidden","GC","CG","location","population")
  table <- d[,..fields]
  for (group in colnames(x)) {
    table[,(paste0("k36_",group)):=x[,group]]
    for (assay in c("original","hard","full"))
       table[,(paste0(assay,"_",group)):=y[[assay]][,group]]
  }
  levels[[type]] <- table
  profiles[[type]] <- list(d=d,x=x,y=y,design=level_covariates(d))
  cat(type,"control",cor(x[,"ctrl"],y$original[,"ctrl"],method="spearman"),
        "change",cor(x[,"mut_minus_ctrl"],y$original[,"mut_minus_ctrl"],method="spearman"),"\n")
}
write_precise(rbindlist(levels),file.path(out,"k36_visibility_levels.tsv.gz"))
saveRDS(profiles,file.path(out,"level_profiles.rds"))
cat("Saved measured and sampled levels in",out,"\n")
