# 51_dyads/section_51i2_location.R
# Is the higher 5hmCG share at a particular subset of positions, or
# does share change at the same positions? Unit: weighted paired CpGs.
# Inputs: 51i1 held-out products by chromosome and stratum.
# Outputs: 51_dyads/tables/composition_location.tsv and composition_omissions.rds.
# Working directory: research/R
# Rscript 51_dyads/section_51i2_location.R

suppressPackageStartupMessages(library(dplyr))
source("51_dyads/positions.R")
source("shared/precision.R")
tables <- "51_dyads/tables"
moments <- data.table::fread(file.path(tables,"composition_moments.tsv.gz"),data.table=FALSE)
splits <- c("batch","sex","diagonal","all","drop_F1","drop_F2","drop_M1","drop_M2")
columns <- c("A","B","ctrl_A","mut_A","ctrl_B","mut_B")

# 1. A weights positions by mutant S times control U, B by control S
# times mutant U. Compare H on either side with the corresponding total.
# Some ratios require an extra control or mutant factor. The earlier zero
# placeholders are omitted wherever the ratio is not defined.
conditional_share <- function(x) {
  a <- x[,,"A"]
  b <- x[,,"B"]
  stopifnot(min(a,b)>0)
  ca <- 100*x[,,"ctrl_A"]/a
  ma <- 100*x[,,"mut_A"]/a
  cb <- 100*x[,,"ctrl_B"]/b
  mb <- 100*x[,,"mut_B"]/b
  estimates <- list(log_SU=log2(a/b),mut_A=ma,ctrl_B=cb,net=ma-cb)
  if (all(ca>0)) estimates <- c(estimates,list(ctrl_A=ca,start_bias=ca-cb,share_A=ma-ca))
  if (all(mb>0)) estimates <- c(estimates,list(mut_B=mb,end_bias=ma-mb,share_B=mb-cb))
  if (all(ca>0) && all(mb>0)) {
    estimates$location <- (estimates$start_bias+estimates$end_bias)/2
    estimates$within <- (estimates$share_A+estimates$share_B)/2
    stopifnot(max(abs(estimates$location+estimates$within-estimates$net))<1e-7)
  }
  estimates
}
pool_terms <- function(x) {
  values <- lapply(splits,function(s) {
    z <- filter(x,split==s)
    z <- z[match(autosomes,z$chrom),]
    stopifnot(nrow(z)==19,identical(z$chrom,autosomes))
    omit_sum(as.matrix(z[columns]))
  })
  # Rows indicate a chromosome omission, columns a library split,
  # and the third dimension the six distinct numerator or weight sums.
  aperm(simplify2array(setNames(values,splits)),c(1,3,2))
}
example <- filter(moments,panel=="atac_loss",window=="flank",weight=="both")
values <- conditional_share(pool_terms(example))
print(vapply(values,function(x) x[1,"all"],0))

# 2. Chromosome omissions keep the pool choices fixed. Library
# intervals instead omit one of the four sex-by-batch strata at a
# time, removing its control and mutant together.
panels <- group_split(group_by(moments,panel,window,weight))
rows <- details <- list()
for (x in panels) {
  key <- x[1,c("panel","window","weight")]
  n <- sum(x$n[x$split=="all"])
  terms <- conditional_share(pool_terms(x))
  details[[paste(unlist(key),collapse=" ")]] <- terms
  for (metric in names(terms)) {
    value <- terms[[metric]]
    genome <- genomic_interval(value[,"all"])
    drop <- value[1,5:8]
    half <- qt(.975,3)*sqrt(.75*sum((drop-mean(drop))^2))
    rows[[length(rows)+1L]] <- data.frame(key,n,metric,genome,
       batch=value[1,1],sex=value[1,2],mixed=value[1,3],lib_lo=genome$value-half,lib_hi=genome$value+half,
       omit_stratum_min=min(drop),omit_stratum_max=max(drop),row.names=NULL)
  }
}
result <- bind_rows(rows)
print(filter(result,weight=="both",metric %in% c("net","location","within"),
        panel %in% c("genes","grid","atac_loss")) %>% dplyr::select(panel,window,metric,value,lo,hi,lib_lo,lib_hi))
write_precise(result,file.path(tables,"composition_location.tsv"),10)
saveRDS(details,file.path(tables,"composition_omissions.rds"))
cat("Estimated composition profiles and omission arrays in",tables,"\n")
