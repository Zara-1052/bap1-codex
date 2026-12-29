# 67_snp_blocks/section_67n3_atac_leave_out.R
# Does the apparent position of ATACmut1 persist under symmetric omission of every library?
# Unit    One ratio and held-out library, with selection repeated after omission.
# Inputs  67n2 library values, all ATAC contrasts and original selection masks.
# Outputs 67_snp_blocks/tables/atac_{loo_positions,paired_medians,selection_summary,position_rank}.tsv
#         and atac_loo_support.tsv.gz.
# From research/R run   Rscript 67_snp_blocks/section_67n3_atac_leave_out.R

source("shared/precision.R")
out <- Sys.getenv("SNP_ANALYSIS","67_snp_blocks/tables")
analysis <- readRDS(file.path(out,"atac_contrasts.rds"))
tests <- analysis$measurements
selection <- analysis$selection
values <- analysis$values
control <- colnames(values)[startsWith(colnames(values),"ATACctrl")]
mutant <- colnames(values)[startsWith(colnames(values),"ATACmut")]
data.table::setDTthreads(1L)

# 1. The first summary emphasized ratios selected without ATACmut1.
# Compare all ratios and selection on the six-mutant effect. Large
# percentages can arise when the original difference was nearly zero.
describe <- function(x) {
  q <- quantile(x,c(0,.25,.5,.75,1),na.rm=TRUE,names=FALSE)
  data.frame(n=sum(!is.na(x)),low=q[1],q25=q[2],median=q[3],q75=q[4],high=q[5],
             absolute_median=median(abs(x),na.rm=TRUE))
}
sets <- list(without=selection$without,all=rep(TRUE,nrow(tests)),six=selection$all_six)
variables <- c("pos_mut1","pos_ctrl1",paste0("chg_drop_",mutant))
summaries <- do.call(rbind,lapply(names(sets),function(choice)
  do.call(rbind,lapply(variables,function(field) data.frame(selection=choice,field,
    describe(tests[[field]][sets[[choice]]]))))))
print(subset(summaries,selection=="without" | field=="chg_drop_ATACmut1"))
write_precise(summaries,file.path(out,"atac_selection_summary.tsv"))

# 2. The 384 contrasts reuse numerator-denominator pairs. Give each
# pair one vote via its median after the original five-digit export.
# Keep independent evidence about effects of that rounding choice.
export <- tests
for (name in names(tests)[vapply(tests,is.double,TRUE)]) {
  export[[name]] <- as.numeric(sprintf("%.5g",tests[[name]]))
}
selected <- subset(export,abs(d5)>2*sdc/sqrt(6))
pairs <- aggregate(cbind(pos_mut1,chg_drop_ATACmut1)~numerator+denominator,selected,median)
print(describe(pairs$pos_mut1))
print(describe(pairs$chg_drop_ATACmut1))
cat(nrow(pairs),"selected of",nrow(unique(tests[c("numerator","denominator")])),"possible pairs across",
    length(unique(selected$method)),"methods and",length(unique(selected$metric)),"metrics\n")
write_precise(pairs,file.path(out,"atac_paired_medians.tsv"))

# 3. The original ATACctrl1 comparator excluded ATACmut1 as well.
# In the symmetric comparison only the target leaves the calculation.
# Re-estimate the control SD even for held-out controls, so threshold
# and selection can change. Inspect ATACctrl1 first.
place_library <- function(id) {
  c <- values[,setdiff(control,id),drop=FALSE]
  m <- values[,setdiff(mutant,id),drop=FALSE]
  delta <- rowMeans(m)-rowMeans(c)
  threshold <- 2*apply(c,1,sd)/sqrt(ncol(c))
  position <- (values[,id]-rowMeans(c))/delta
  data.frame(tests[1:4],lib=id,delta,threshold,pos=position,selected=abs(delta)>threshold)
}
example <- place_library("ATACctrl1")
print(describe(example$pos[example$selected]))
support <- do.call(rbind,lapply(c(control,mutant),place_library))
write_precise(support,file.path(out,"atac_loo_support.tsv.gz"))
rank <- do.call(rbind,lapply(c(control,mutant),function(id) {
  z <- subset(support,lib==id & selected)
  x <- describe(z$pos)
  data.frame(lib=id,n_selected=x$n,median_position=x$median,q25=x$q25,q75=x$q75)
}))
print(rank)
write_precise(rank,file.path(out,"atac_loo_positions.tsv"))

# 4. The historical text compared ATACmut1 with five controls.
# Determine the count explicitly using all six held-out medians.
target <- rank$median_position[rank$lib=="ATACmut1"]
order <- data.frame(lib=rank$lib,median=rank$median_position,below_mut1=rank$median_position<target,
                    control=rank$lib %in% control)
print(table(order$below_mut1,order$control))
write_precise(order,file.path(out,"atac_position_rank.tsv"))
cat("Saved symmetric and original leave-one-out comparisons in",out,"\n")
