# 67_snp_blocks/section_67q7_close_pairs.R
# Do the two most similar within-assay carrier profiles also agree on dosage?
# Unit    A jointly observed Mb and ordered library pair.
# Inputs  67h measured and confident dosage, 67q binary profiles and retained k6 ratios.
# Outputs 67_snp_blocks/genome/{close_pairs.tsv,close_pair_windows.tsv.gz}.
# From research/R run   Rscript 67_snp_blocks/section_67q7_close_pairs.R

source("shared/precision.R")
out <- "67_snp_blocks/genome"
segmented <- readRDS("67_snp_blocks/tables/library_windows.rds")
carrier <- readRDS(file.path(out,"historical/carrier_matrix.rds"))
lookup <- "../reviews/opus_audit/snp_blocks/verify/results/genome_window_calls.tsv.gz"
data.table::setDTthreads(1L)
ratio <- data.table::fread(lookup,select=c("chrom","mb","lib","nn","r"),data.table=FALSE)
pairs <- data.frame(first=c("RNAseqLateMut6","ATACmut2"),second=c("RNAseqLateMut7","ATACmut3"))

# 1. The two weakly discordant carrier pairs were highlighted after
# examining the rankings. The review gave directional het/hom counts
# without recording the precise thresholding operation. Keep each
# fully specified definition and its own coverage denominator.
ratio_dose <- function(d,assay) {
  if (assay=="identity") {
    value <- ifelse(d$r<.08,0L,ifelse(d$r>=.75 & d$r<=1.3,1L,ifelse(d$r>=1.7,2L,NA_integer_)))
    value[d$nn<150] <- NA_integer_
  } else {
    value <- ifelse(d$r<.1,0L,ifelse(d$r>=.7 & d$r<1.4,1L,ifelse(d$r>=1.4,2L,NA_integer_)))
    value[d$nn<200] <- NA_integer_
  }
  data.frame(id=paste(d$chrom,d$mb,sep=":"),lib=d$lib,dose=value)
}

# 2. Compare the binary test, both 67h dosage matrices and the two
# verifier definitions. A non-B6 window in one library alone is a
# carrier disagreement. A 1 vs 2 call is visible only with dosage.
compare <- function(a,b,source,name) {
  x <- source[,a]
  y <- source[,b]
  data.frame(first=a,second=b,method=name,id=rownames(source),x=as.integer(x),y=as.integer(y),
    joint=!is.na(x) & !is.na(y),carrier_either=x>0 | y>0,
    different_carrier=(x>0)!=(y>0),het_hom=x==1 & y==2,hom_het=x==2 & y==1)
}
detail <- list()
for (i in seq_len(nrow(pairs))) {
  a <- pairs$first[i]
  b <- pairs$second[i]
  detail[[paste(i,"binary")]] <- compare(a,b,carrier,"k6_binary")
  detail[[paste(i,"measured")]] <- compare(a,b,segmented$dose,"primary_measured")
  detail[[paste(i,"confident")]] <- compare(a,b,segmented$confident,"primary_confident")
  for (rule in c("identity","mixture")) {
    values <- ratio_dose(subset(ratio,lib %in% c(a,b)),rule)
    unique_ids <- unique(values$id)
    m <- matrix(NA_integer_,length(unique_ids),2,dimnames=list(unique_ids,c(a,b)))
    m[cbind(match(values$id,unique_ids),match(values$lib,c(a,b)))] <- values$dose
    detail[[paste(i,rule)]] <- compare(a,b,m,rule)
  }
}
results <- do.call(rbind,detail)
measured <- subset(results,joint)
summary <- aggregate(cbind(joint,carrier_either,different_carrier,het_hom,hom_het)~first+second+method,
                     measured,sum)
summary$discordance <- with(summary,different_carrier/carrier_either)
print(summary)
write_precise(results,file.path(out,"close_pair_windows.tsv.gz"))
write_precise(summary,file.path(out,"close_pairs.tsv"))
cat("Saved observed and missing calls under each rule to",out,"\n")
