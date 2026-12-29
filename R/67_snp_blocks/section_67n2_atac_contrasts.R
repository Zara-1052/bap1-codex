# 67_snp_blocks/section_67n2_atac_contrasts.R
# Does ATACmut1 move the mutant mean, and where does it fall on other libraries' scale?
# Unit    One library in one signal ratio, counting method and metric.
# Inputs  20e ATAC library-level log2 ratios, with an optional archived-input route.
# Outputs 67_snp_blocks/tables/{atacmut1_sensitivity,atac_selection,atac_values}.tsv,
#         atac_sensitivity_recomputed.tsv.gz and atac_contrasts.rds.
# From research/R run   Rscript 67_snp_blocks/section_67n2_atac_contrasts.R

source("shared/precision.R")
out <- Sys.getenv("SNP_ANALYSIS","67_snp_blocks/tables")
path <- Sys.getenv("SNP_ATAC","20_fragments/tables/ATAC_ratios.tsv.gz")
ratios <- read.delim(path,na.strings=c("","NA"))
fields <- c("numerator","denominator","method","metric")
control <- paste0("ATACctrl",1:6)
mutant <- paste0("ATACmut",1:6)
ids <- c(control,mutant)
data.table::setDTthreads(1L)
dir.create(out,showWarnings=FALSE,recursive=TRUE)

# 1. One row per combination. Keep the numerator and denominator
# separate because comparisons with the same numerator can use
# different references. Inspect duplicate or absent samples first.
key <- function(x) do.call(paste,c(x[fields],sep="|"))
bad <- duplicated(ratios[c(fields,"sample")])
if (any(bad)) {
  print(head(ratios[bad,]))
  stop("Repeated library within a ratio")
}
roster <- unique(ratios[fields])
roster <- roster[with(roster,order(numerator,denominator,method,metric,method="radix")),]
values <- matrix(NA_real_,nrow(roster),length(ids),dimnames=list(key(roster),ids))
i <- match(key(ratios),key(roster))
j <- match(ratios$sample,ids)
stopifnot(!anyNA(i),!anyNA(j))
values[cbind(i,j)] <- ratios$value
valid <- rowSums(is.finite(values))==length(ids)
print(table(valid))
write_precise(data.frame(roster,valid,values),file.path(out,"atac_values.tsv"))
values <- values[valid,,drop=FALSE]
roster <- roster[valid,]
example <- "FrankLate|FrankEarly|proper|core_ratio"
print(values[example,])

# 2. On the mutant-control scale, 0 is the mean of six controls
# and 1 the mean of the five other mutants. The same-date control
# has its own baseline from the five *remaining* controls.
c6 <- values[,control]
m6 <- values[,mutant]
m5 <- values[,mutant[-1]]
c5 <- values[,control[-1]]
d6 <- rowMeans(m6)-rowMeans(c6)
d5 <- rowMeans(m5)-rowMeans(c6)
control_delta <- rowMeans(m5)-rowMeans(c5)
pos_mut1 <- ifelse(d5!=0,(m6[,1]-rowMeans(c6))/d5,NA_real_)
pos_ctrl1 <- ifelse(control_delta!=0,(c6[,1]-rowMeans(c5))/control_delta,NA_real_)
change <- ifelse(d6!=0,100*(d5-d6)/d6,NA_real_)
sdc <- apply(c6,1,stats::sd)
sdm <- apply(m5,1,stats::sd)
comparisons <- data.frame(roster,delta_6v6=d6,delta_5v6=d5,change_pct=change,
  mut1_position_ctrl0_mut1=pos_mut1,sd_ctrl=sdc,sd_mut_wo=sdm,ctrl1_position_ctrl0_mut1=pos_ctrl1)
print(comparisons[key(comparisons)==example,])
write_precise(comparisons,file.path(out,"atacmut1_sensitivity.tsv"))

# 3. Apply the reviewer's leave-one-out comparison to every mutant.
# Keep all 792 combinations. The selected subset is defined by a
# contrast without ATACmut1 and a threshold based solely on controls.
independent <- data.frame(roster,d6,d5,sdc,pos_mut1,pos_ctrl1)
for (id in mutant) {
  d_without <- rowMeans(values[,setdiff(mutant,id)])-rowMeans(c6)
  independent[[paste0("chg_drop_",id)]] <- 100*(d_without-d6)/d6
}
selection <- data.frame(roster,threshold=2*sdc/sqrt(ncol(c6)),
  without=abs(d5)>2*sdc/sqrt(ncol(c6)),all_six=abs(d6)>2*sdc/sqrt(ncol(c6)),
  direction_changed=sign(d5)!=sign(d6))
print(with(selection,table(without,all_six,direction_changed)))
write_precise(selection,file.path(out,"atac_selection.tsv"))
write_precise(independent,file.path(out,"atac_sensitivity_recomputed.tsv.gz"))
saveRDS(list(values=values,measurements=independent,selection=selection),
        file.path(out,"atac_contrasts.rds"))
cat(sum(selection$without),"of",nrow(selection),"chromatin contrasts selected. Saved in",out,"\n")
