# 29_marker/section_29m12_positional_density.R
# Is H3K27ac lower in the interior of H3K27me1 gains than near transcript starts?
# Unit    A per-library contrast using both parts of the same eligible regions.
# Inputs  29c12 depths and metadata, 29m09–11 measured parts and weights, 29m05 draws.
# Outputs 29_marker/tables/marker_parts_initial_{effects,libraries} and
#         library designs, with the optional H2AK119ub results in extension.
# From research/R in mariner_env run
# Rscript 29_marker/section_29m12_positional_density.R

library(data.table)
setDTthreads(1L)
source("29_marker/part_density.R")
out <- "29_marker/tables"
sites <- fread(file.path(out,"marker_parts_sites.tsv.gz"),na.strings="NA")
support <- fread(file.path(out,"marker_parts_initial_support.tsv"))
weights <- fread(file.path(out,"marker_parts_initial_weights.tsv.gz"))
draws <- as.matrix(fread(file.path(out,"chromosome_draws.tsv.gz")))
stage <- match.arg(Sys.getenv("BAP1_MARKER_SET","initial"),c("initial","all"))
folder <- if (stage=="initial") out else "29_marker/extension"
prefix <- file.path(folder,paste0("marker_parts_",stage,"_"))
labels <- c("me1","ac","adult","k4",if (stage=="all") "ub")

# 29m12.1  Inspect the actual samples and a single paired position comparison ----
# Keep three H3K4me3 libraries per genotype by omitting the unmatched
# January control. This mark serves as a check on promoter enrichment.
panels <- setNames(lapply(labels,function(tag) part_panel(sites,tag)),labels)
k4 <- fread("29_coding/tables/coding_k4_libraries.tsv")
print(k4[,.(key,condition,collection,sex,used=key %in% panels$k4$meta$key)])
print(panels$ac$design)
saveRDS(lapply(panels,"[[","design"),file.path(folder,"position_designs.rds"))
info <- support[first=="gain" & other=="other" & match=="position",..part_keys]
pair <- comparison_rows(sites,weights,info,by_part=TRUE)
one <- contrast_parts(pair,panels$ac,"map30",draws)
print(one$libraries[group=="mut" & area!="whole"])
print(one$effects[group=="mut"])

# 29m12.2  Separate a positional shift from a difference between genotypes ----
# For each sample, first take the log2 ratio of weighted mean
# densities in the two arms. Then subtract the promoter contrast
# from the interior contrast. The library t interval and the chromosome
# interval reflect different sources of variation.
effects <- libraries <- list()
for (i in seq_len(nrow(support))) {
  info <- support[i,..part_keys]
  pair <- comparison_rows(sites,weights,info,by_part=TRUE)
  for (tag in labels) for (method in c("map30","unique")) {
    stamp <- cbind(info,mark=tag,mode=method)
    result <- contrast_parts(pair,panels[[tag]],method,draws)
    libraries[[length(libraries)+1L]] <- cbind(result$libraries,stamp)
    effects[[length(effects)+1L]] <- cbind(stamp,result$effects)
  }
}
results <- rbindlist(effects)
print(results[first=="gain" & other=="other" & match=="position" & mode=="map30" &
      group=="mut" & area=="interior_minus_promoter",.(mark,estimate,low,high,chr_low,chr_high)])
write_precise(results,paste0(prefix,"effects.tsv"))
write_precise(rbindlist(libraries),paste0(prefix,"libraries.tsv.gz"))
cat("Saved",nrow(results),"regional contrasts and the per-library measurements in",folder,"\n")
