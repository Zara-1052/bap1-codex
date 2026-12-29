# 29_me1_design/section_29md13_sample_influence.R
# How often is one preparation responsible for the direction or significance of a coding-gene change?
# Unit    one original coding-gene call and one omitted library
# Inputs  29md01 sample order and 29md02 complete and leave-one-library-out fits
# Outputs 29_me1_design/tables/ me1_omission_summary.tsv and me1_omission_sites.tsv.gz
# From research/R in mariner_env run
# Rscript 29_me1_design/section_29md13_sample_influence.R

library(data.table)
setDTthreads(1L)
source("29_me1_design/effect_comparisons.R")
out <- me1_root
inputs <- fit_profiles("coding")
d <- inputs$d
s <- inputs$s
models <- inputs$profiles

# 29md13.1  Measure each omitted sample's contribution ----
# A fit can disappear after removal if the total count crosses
# the threshold. Keep this separate from a reversal of sign.
summaries <- loci <- list()
for (norm in scales) {
  main <- models[[paste0(norm,"_main")]]
  ids <- paste0(norm,"_omit",seq_len(nrow(s)))
  z <- vapply(models[ids],function(x)x$logFC,numeric(nrow(d)))
  q_omit <- vapply(models[ids],function(x)x$q,numeric(nrow(d)))
  product <- z*main$logFC
  shift <- abs(z-main$logFC)
  for (direction in c("gain","loss")) {
    sign <- if (direction=="gain") 1 else -1
    selected <- which(main$q<.05 & sign*main$logFC>0)
    for (j in seq_len(nrow(s))) {
      same <- is.finite(product[selected,j]) & product[selected,j]>0
      reverse <- is.finite(product[selected,j]) & product[selected,j]<0
      n <- shift[selected,j]
      calls <- is.finite(q_omit[selected,j]) & q_omit[selected,j]<.05
      summaries[[length(summaries)+1L]] <- data.table(norm,direction,omitted=s$key[j],age=s$age[j],sex=s$sex[j],
            genotype=s$condition[j],n=length(selected),kept=sum(is.finite(n)),same=sum(same),reverse=sum(reverse),
            recovered=sum(same & calls),significant_reverse=sum(reverse & calls),median_abs_shift=median(n,na.rm=TRUE),
            p95_abs_shift=as.numeric(quantile(n,.95,na.rm=TRUE)))
    }
  }

  # 29md13.2  Retain the largest observed effect shift per gene ----
  # Use the original sample order for ties. Identify how many
  # of the eight omissions leave the change eligible.
  i <- which(main$q<.05)
  delta <- shift[i,]
  delta[is.na(delta)] <- -1
  largest <- max.col(delta,ties.method="first")
  valid <- rowSums(is.finite(z[i,]))
  stopifnot(min(valid)>0L)
  records <- d[i,.(id,name,chrom)]
  records[,norm:=norm]
  records[,direction:=ifelse(main$logFC[i]>0,"gain","loss")]
  records[,c("main","q"):=list(main$logFC[i],main$q[i])]
  records[,eligible:=valid]
  records[,same:=rowSums(product[i,]>0,na.rm=TRUE)]
  records[,opposite:=rowSums(product[i,]<0,na.rm=TRUE)]
  records[,significant_same:=rowSums(product[i,]>0 & q_omit[i,]<.05,na.rm=TRUE)]
  records[,maximum_change:=delta[cbind(seq_along(i),largest)]]
  records[,influential:=s$key[largest]]
  records[,minimum:=apply(z[i,],1L,min,na.rm=TRUE)]
  records[,maximum:=apply(z[i,],1L,max,na.rm=TRUE)]
  loci[[norm]] <- records
}
table <- rbindlist(loci)
print(table[order(-maximum_change),.(id,name,norm,direction,main,maximum_change,influential)][1:6])
write_precise(rbindlist(summaries),file.path(out,"me1_omission_summary.tsv"))
write_precise(table,file.path(out,"me1_omission_sites.tsv.gz"))
cat("Saved",nrow(table),"site-by-normalization checks in",out,"\n")
