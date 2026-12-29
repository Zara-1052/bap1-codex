# 29_marker/section_29m13_short_regions.R
# Does losing short or poorly visible interiors change the H3K27ac comparison?
# Unit    A region's genotype mean density, including regions absent from 29m11.
# Inputs  27f alignment mask, 29m05 draws, 29m07 whole means and 29m09–10 part counts.
# Outputs 29_marker/tables/marker_mass_initial_{levels,contrasts,membership,
#         examples,sites}. Optional 'all' adds H2AK119ub in extension.
# From research/R in mariner_env run
# Rscript 29_marker/section_29m13_short_regions.R

library(data.table)
setDTthreads(1L)
source("29_marker/part_distribution.R")
out <- "29_marker/tables"
d <- fread(file.path(out,"marker_parts_sites.tsv.gz"),na.strings="NA")
pieces <- fread(file.path(out,"marker_parts.tsv.gz"))
draws <- as.matrix(fread(file.path(out,"chromosome_draws.tsv.gz")))
hidden_dir <- "27_esc/tables/regions/hidden"
stage <- match.arg(Sys.getenv("BAP1_MARKER_SET","initial"),c("initial","all"))
folder <- if (stage=="initial") out else "29_marker/extension"
prefix <- file.path(folder,paste0("marker_mass_",stage,"_"))
previous <- fread(file.path(folder,paste0("marker_checked_",stage,"_means.tsv")))
labels <- c("me1","adult","ac","k4",if (stage=="all") "ub")

# 29m13.1  Identify the regions without a comparable interior ----
# Revisit all tested regions. 'less_hidden' requires at least half
# the sequence visible in each of the promoter and interior parts.
sites <- visibility_by_part(d,pieces,hidden_dir)
sets <- position_sets(sites)
print(sites[class=="gain",.(n=.N,median_bp=median(as.numeric(gene_bp)),no_interior=sum(interior_bp==0L),
         short_interior=sum(interior_bp<1000L),short_promoter=sum(promoter_bp<1000L)),by=eligible])
print(vapply(sets,sum,0))

# 29m13.2  Trace the omitted contribution for mutant H3K27ac ----
# Average the library densities first, then average these values
# across regions. This differs from the mean log ratios in 29m12.
ac <- part_panel(d,"ac")
signal <- ac$density$map30$whole[,ac$meta$condition=="mut",drop=FALSE]
mean_ac <- library_means(signal)
ac_rank <- 100*(rank(mean_ac,ties.method="average")-.5)/nrow(d)
print(omitted_contribution(sites,"ac","mut",mean_ac,ac_rank))
print(distribution_tests(sites,mean_ac,sets$missing,"whole",draws)$contrasts)

# 29m13.3  Compare the full distribution and a capped sensitivity ----
# Regions without both parts can contribute only whole-region
# measurements to a group contrast. A zero-width part stays NA in
# the per-region table, even if the parent has a nonzero count.
levels <- effects <- membership <- list()
for (tag in labels) {
  panel <- if (tag=="ac") ac else part_panel(d,tag)
  for (gt in c("ctrl","mut")) {
    y <- lapply(panel$density$map30,function(x) library_means(x[,panel$meta$condition==gt,drop=FALSE]))
    percentile <- 100*(rank(y$whole,ties.method="average")-.5)/nrow(sites)
    base <- paste0(tag,"_",gt,"_")
    sites[,(paste0(base,"whole")):=y$whole]
    sites[,(paste0(base,"rank")):=percentile]
    sites[,(paste0(base,"promoter")):=y$promoter]
    sites[,(paste0(base,"interior")):=y$interior]
    if (tag!="k4") {
      prior <- previous[first=="gain" & other=="other" & population=="all" &
                        method=="raw" & field==paste0(base,"density")]
      actual <- c(mean(y$whole[d$class=="gain"]),mean(y$whole[d$class=="other"]))
      stopifnot(nrow(prior)==1L,max(abs(actual-c(prior$first_mean,prior$other_mean)))<1e-9)
    }
    membership[[length(membership)+1L]] <- omitted_contribution(sites,tag,gt,y$whole,percentile)
    for (label in names(sets)) {
      positions <- if (label %in% c("all","missing")) "whole" else areas
      for (part in positions) {
        stamp <- data.table(mark=tag,condition=gt,population=label,area=part)
        test <- distribution_tests(sites,y[[part]],sets[[label]],part,draws)
        levels[[length(levels)+1L]] <- cbind(stamp,test$levels)
        effects[[length(effects)+1L]] <- cbind(stamp,test$contrasts)
      }
    }
  }
}
ratios <- rbindlist(effects)
examples <- sites[M25_gene %in% c("Reck","Plxnb1","Elovl2")]
stopifnot(nrow(examples)==3L,all(examples$class=="gain"))
print(ratios[condition=="mut" & tail=="gain" & method=="density" & area=="interior",
             .(mark,population,n_first,n_other,ratio,lo,hi)])
write_precise(rbindlist(levels),paste0(prefix,"levels.tsv"))
write_precise(ratios,paste0(prefix,"contrasts.tsv"))
write_precise(rbindlist(membership),paste0(prefix,"membership.tsv"))
write_precise(examples,paste0(prefix,"examples.tsv"))
write_precise(sites,paste0(prefix,"sites.tsv.gz"))
cat("Saved",nrow(ratios),"density contrasts and all",nrow(sites),"regions in",folder,"\n")
