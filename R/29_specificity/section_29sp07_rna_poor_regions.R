# 29_specificity/section_29sp07_rna_poor_regions.R
# Does H3K36me3 track H3K27me3 at positions without nearby nuclear RNA?
# Unit    a historical H3K27me3 interval, its reference stratum and independent control halves
# Inputs  29sp02 all reference signals and 29sp05 active profiles
# Outputs 29_specificity/tables/ quiet correlations, gradients, memberships and selected active-site effects
# From research/R in mariner_env run
# Rscript 29_specificity/section_29sp07_rna_poor_regions.R

library(data.table)
setDTthreads(1L)
source("29_specificity/quiet_profiles.R")
out <- specific_root
ref <- readRDS(file.path(out,"regions.rds"))[region=="reference"]
active <- readRDS(file.path(out,"active_arms.rds"))
x <- summarize_tracks(ref)
contrast <- summarize_tracks(active)
groups <- quiet_groups(ref)
statistic <- c("c","m","d","logd")
other <- setdiff(primary_marks,"k36me3")

# 29sp07.1  Recalculate each measurement before applying restrictions ----
# An absent gene annotation, absent acetylation calls and zero
# regional RNA provide distinct filters. The additional P60
# restriction asks for independent H3K27me3 peak support.
membership <- cbind(ref[,.(landmark,chrom,start,end,n_read_max)],as.data.table(groups))
print(colSums(membership[,names(groups),with=FALSE]))
write_precise(membership,file.path(out,"quiet_membership.tsv.gz"))
fields <- c("landmark","chrom","center","tag","me3_c","me3_m","me3_d","k36me3_c","k36me3_m",
            "k36me3_d","k36me3_logd","k36me2_logd","ac_logd","ub_logd","ring_logd")
write_precise(contrast[tag!="other",..fields],file.path(out,"specificity_site_effects.tsv"))

# 29sp07.2  Compare reference levels and response directions ----
# Measure both Spearman and Pearson associations. A correlation
# in RNA-poor windows does not identify the binding specificity
# of either antibody.
correlations <- gradients <- labels <- list()
for (group_name in names(groups)) {
  z <- x[which(groups[[group_name]])]
  for (stage in statistic) {
    k36 <- z[[paste0("k36me3_",stage)]]
    for (mark in other) {
      y <- z[[paste0(mark,"_",stage)]]
      correlations[[length(correlations)+1L]] <- data.table(set=group_name,n=nrow(z),mark=mark,stat=stage,
        rho=cor(k36,y,method="spearman"),r=cor(k36,y))
    }
  }

  # 29sp07.3  Rank by one H3K27me3 half and measure the other ----
  # The first qualifying decile receives boundary ties. A
  # repeated boundary can leave an entire decile empty.
  for (condition in c("ctrl","mut")) {
    h <- lab_values(z,"me3",condition)
    a <- lab_values(z,"k36me3",condition)
    for (first in c(0L,2L)) {
      index <- half_indices(first)
      score <- rowMeans(h[,index$select])
      cut <- quantile(score,.1+(0:8)*.1,names=FALSE)
      decile <- findInterval(score,cut,left.open=TRUE)+1L
      labels[[length(labels)+1L]] <- data.table(set=group_name,condition=condition,selection_half=first,
              landmark=z$landmark,decile=decile)
      for (j in 1:10) {
        i <- which(decile==j)
        if (!length(i)) next
        held <- mean(h[i,index$test])
        value <- mean(a[i,,drop=FALSE])
        gradients[[length(gradients)+1L]] <- data.table(set=group_name,condition=condition,selection_half=first,
               decile=j,n=length(i),selected_me3=mean(score[i]),held_me3=held,k36me3=value,
               ratio=if (held>0) value/held else NA_real_)
      }
    }
  }
}
pairs <- rbindlist(correlations)
response <- rbindlist(gradients)
print(pairs[set=="quiet_zero" & mark=="me3"])
print(response[set=="quiet_zero" & condition=="mut" & selection_half==0L])
write_precise(pairs,file.path(out,"specificity_quiet_corr.tsv"))
write_precise(response,file.path(out,"specificity_quiet_gradient.tsv"))
write_precise(rbindlist(labels),file.path(out,"quiet_deciles_by_half.tsv.gz"))
cat("Saved",nrow(pairs),"comparisons and",nrow(response),"nonempty deciles in",out,"\n")
