# 94_chipseeker/section_94c06_category_shares.R
# Among tested peaks with a gain or loss, what fraction maps to each genomic feature?
# Unit    A measured interval, assigned one primary feature by ChIPseeker.
# Inputs  94c05 annotation labels and eligible populations.
# Outputs 94_chipseeker/tables/{fractions_fine.tsv.gz,fractions_coarse.tsv.gz,
#         chromosome_counts.rds,peak_widths.tsv}.
# From research/R run
# Rscript 94_chipseeker/section_94c06_category_shares.R

source("94_chipseeker/population.R")
levels <- list(fine=fine_levels,coarse=coarse_levels)
example <- subset(specifications,label=="adult_H2AK119ub" & geometry=="lab_summit" &
                                  tss==1000 & filter=="primary")
d <- population(example)
print(head(d[c("row","cls","chr","start","end","fine","coarse")]))

# 1. Separate denominators for up, down and the remaining tested
# peaks. Historical output labels the third group invariant. These
# peaks did not pass the nominal FDR cutoff for a differential call.
chromosome_counts <- function(x,bins) {
  counts <- table(cls=factor(x$cls,states),category=factor(x[[bins]],levels[[bins]]),chr=x$chr)
  stopifnot(sum(counts)==nrow(x))
  counts
}
observed <- chromosome_counts(d,"coarse")
print(apply(observed,1:2,sum))
losses <- apply(observed,1:2,sum)["down",]
cat("Adult H2AK119ub promoter share among losses",losses["Promoter"]/sum(losses),"\n")

# 2. Wilson intervals describe sampling peaks as independent records.
# A class with no calls has no estimated fraction. The chromosome
# comparison in 94c07 addresses correlation between nearby peaks.
wilson <- function(k,n) {
  z <- qnorm(.975)
  f <- if (n>0) k/n else rep(NA_real_,length(k))
  middle <- (f+z^2/(2*n))/(1+z^2/n)
  half <- z*sqrt(f*(1-f)/n+z^2/(4*n^2))/(1+z^2/n)
  data.frame(k,n,frac=f,lo=pmax(0,middle-half),hi=pmin(1,middle+half))
}
shares <- function(counts) {
  t <- apply(counts,1:2,sum)
  all_classes <- rbind(all=colSums(t),t)
  do.call(rbind,lapply(rownames(all_classes),function(cls) {
    k <- all_classes[cls,]
    data.frame(cls,category=names(k),wilson(k,sum(k)),row.names=NULL)
  }))
}
print(subset(shares(observed),category=="Promoter"))

# 3. Keep each chromosome's full count table for deleting it later.
# Width is measured on the tested peak rather than its summit.
totals <- tables <- widths <- list()
for (k in seq_len(nrow(specifications))) {
  meta <- specifications[k,]
  x <- population(meta)
  identity <- comparison_id(meta)
  tables[[identity]] <- lapply(names(levels),function(bins) chromosome_counts(x,bins))
  names(tables[[identity]]) <- names(levels)
  for (bins in names(levels)) {
    estimate <- shares(tables[[identity]][[bins]])
    totals[[paste(identity,bins)]] <- data.frame(meta[comparison_fields],bins,estimate,row.names=NULL)
  }
  if (meta$geometry=="fullpeak" && meta$tss==1000 && meta$filter=="primary") {
    widths[[identity]] <- do.call(rbind,lapply(sort(unique(x$cls)),function(group) {
      value <- x$peak_width[x$cls==group]
      q <- quantile(value,c(.25,.5,.75),names=FALSE)
      data.frame(label=meta$label,cls=group,count=length(value),mean=mean(value),std=sd(value),
          min=min(value),"25%"=q[1],"50%"=q[2],"75%"=q[3],max=max(value),check.names=FALSE)
    }))
  }
}
saveRDS(tables,file.path(table_dir,"chromosome_counts.rds"))
all_rates <- do.call(rbind,totals)
for (bins in names(levels)) {
  saved <- all_rates[all_rates$bins==bins,setdiff(names(all_rates),"bins")]
  write_precise(saved,file.path(table_dir,paste0("fractions_",bins,".tsv.gz")))
}
width_table <- do.call(rbind,widths)
print(width_table)
write_precise(width_table,file.path(table_dir,"peak_widths.tsv"))
cat("Saved",nrow(all_rates),"feature proportions and",length(tables),"chromosome tables in",table_dir,"\n")
