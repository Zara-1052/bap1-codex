# 29_me1_design/section_29md12_pair_directions.R
# Does a selected effect point the same way in every permitted pairing?
# Unit    a gene or reported union, signed by the originating FDR call and checked within each date
# Inputs  29md01 ordered counts and sex-date strata, 29md02 fits, 29md08 scale vectors
# Outputs 29_me1_design/tables/ direction checks, pre-correction results and near-zero estimates by ID
# From research/R in mariner_env run
# Rscript 29_me1_design/section_29md12_pair_directions.R

library(data.table)
setDTthreads(1L)
source("29_me1_design/effect_comparisons.R")
out <- me1_root

# 29md12.1  Preserve both orderings of the P78 males ----
# The date means are invariant to the ordering, whereas the
# number of positions with all positive differences can change.
direction_counts <- function(m) {
  first <- m[,1:2,drop=FALSE]
  late <- m[,3:4,drop=FALSE]
  alternative <- m[,5:6,drop=FALSE]
  positive <- function(x) rowSums(x>0)==ncol(x)
  measures <- data.table(n=nrow(m),both_dates_positive=sum(positive(m[,7:8,drop=FALSE])),
     both_dates_negative=sum(positive(-m[,7:8,drop=FALSE])),
     all_nominal_positive=sum(positive(cbind(first,late))),
     all_alternate_positive=sum(positive(cbind(first,alternative))),
     all_permitted_positive=sum(positive(m[,1:6,drop=FALSE])),
     all_permitted_negative=sum(positive(-m[,1:6,drop=FALSE])))
  for (field in colnames(m))
    measures[,(paste0(field,c("_positive","_median"))):=list(sum(m[,field]>0),median(m[,field]))]
  measures
}
all_ties <- list()
for (region in c("coding","ref_raw")) {
  data <- fit_profiles(region)
  sizes <- fread(file.path(out,paste0("pca_scales_",region,".tsv")),dec=".")
  stopifnot(identical(sizes$key,data$s$key))
  responses <- list()
  for (scale_name in c("raw",scales)) {
    delta <- paired_changes(data$y,sizes[[scale_name]])
    index <- which((delta$before!=delta$after) | cbind(matrix(FALSE,nrow(data$y),6L),delta$failed),arr.ind=TRUE)
    if (nrow(index)) {
      i <- index[,1L]
      j <- index[,2L]
      all_ties[[length(all_ties)+1L]] <- data.table(scope=region,scale=scale_name,id=data$d$id[i],
         position=colnames(delta$before)[j],raw=delta$before[index],corrected=delta$after[index],
         failed_initial_check=cbind(matrix(FALSE,nrow(data$y),6L),delta$failed)[index])
    }
    responses[[scale_name]] <- delta
  }

  # 29md12.2  Count the same masks before and after resolving ties ----
  # The earlier allclose comparison used only relative error
  # and stopped at a numerical cancellation. The later version
  # treats absolute differences below 10^-12 as exact zero.
  for (version in c("before","after")) {
    records <- list()
    for (norm in scales) for (scale_name in c("raw",norm)) {
      scores <- responses[[scale_name]][[version]]
      for (set in selected_calls(data$profiles,norm)) {
        x <- set$sign*scores[set$use,,drop=FALSE]
        key <- data.table(scope=region,definition=norm,scale=scale_name,source=set$label,direction=set$direction)
        records[[length(records)+1L]] <- cbind(key,direction_counts(x))
      }
    }
    tab <- rbindlist(records)
    filename <- if (version=="before") "_directions_without_ties.tsv" else "_directions.tsv"
    write_precise(tab,file.path(out,paste0("me1_",region,filename)))
    if (version=="before") initial <- tab else {
      fields <- grep("_(negative|positive)$",names(tab),value=TRUE)
      differences <- as.matrix(tab[,..fields])-as.matrix(initial[,..fields])
      cat(region,sum(differences!=0L),"changed direction counts after resolving ties\n")
    }
  }
}
ties <- rbindlist(all_ties)
print(ties[failed_initial_check==TRUE][1L])
write_precise(ties,file.path(out,"direction_ties.tsv"))
cat("Saved signed collection checks and roundoff records in",out,"\n")
