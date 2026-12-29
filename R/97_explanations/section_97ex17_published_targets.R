# 97_explanations/section_97ex17_published_targets.R
# How many reported targets lie inside the HA-BAP1 set in mouse ESCs?
# Unit    One disjoint area in the published three-set diagram.
# Inputs  The seven labels in support/conway_panel_b.tsv, read manually
#         from the retained 727 × 779 pixel Conway et al. Figure 1B.
# Outputs 97_explanations/tables/conway_targets.tsv and cited_sources.tsv.
# From research/R in mariner_env run   Rscript 97_explanations/section_97ex17_published_targets.R

source("shared/precision.R")
out <- "97_explanations/tables"
labels <- read.delim("97_explanations/support/conway_panel_b.tsv")
articles <- read.delim("../reviews/synthesis_mechanism/sources.tsv",quote="")
comparison <- read.delim("../literature/reciprocal.tsv",quote="")
ids <- c("PMC4707072","PMC8683082","PMC11352909","PMC9295050","PMC11624362","PMC8091973")

# 1. Count the green circle once, including its three small shared
# areas. Pixel locations refer to the number labels in the original
# file, measured from the upper left. The other two circles contain
# genes that need not be HA-BAP1 targets.
stopifnot(!anyDuplicated(labels$region),all(labels$label_x_px<727),
          all(labels$label_y_px<779),all(labels$genes>0))
print(labels)
inside <- subset(labels,inside_HA_BAP1)
only <- inside$genes[inside$region=="green only"]
shared <- sum(inside$genes[inside$region!="green only"])
targets <- data.frame(pmcid="PMC8428331",panel=unique(inside$panel),
                      HA_BAP1_only=only,also_in_another_circle=shared,total=only+shared)
print(targets)
write_precise(targets,file.path(out,"conway_targets.tsv"))

# 2. Keep these published labels distinct from observations in the
# current mice. The gene count is reconstructed from the authors'
# diagram. No new peak calls or cerebellar targets are inferred.
named <- articles[match(ids,articles$pmcid),c("pmcid","pmid","doi","publication_year")]
conway <- subset(comparison,pmcid==targets$pmcid)
sources <- rbind(data.frame(pmcid=conway$pmcid,pmid=conway$id,doi=conway$doi,
                            publication_year=conway$pubYear),named)
stopifnot(!anyNA(sources),!anyDuplicated(sources$pmcid))
print(sources)
write_precise(sources,file.path(out,"cited_sources.tsv"))
cat("Saved the source identifiers and published count in",out,"\n")
