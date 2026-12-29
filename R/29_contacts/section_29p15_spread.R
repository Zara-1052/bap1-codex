# 29_contacts/section_29p15_spread.R
# Could substantial changes at individual partners coexist with little average contact preference?
# Unit    a promoter's paired log2(1 + O/E) difference in one library
# Inputs  29p07 ordered sites, 29p08 ICE contact maps and 29p10 within-promoter assignments
# Outputs 29_contacts/tables/ pif_variation.tsv, pif_variation_sites.tsv.gz and every allocation
# Working directory research/R
# Rscript 29_contacts/section_29p15_spread.R

library(data.table)
setDTthreads(1L)
source("29_contacts/partner_rankings.R")
d <- partner_sites()
ice <- contact_matrix(d,contact_measurements(),"ice")
ranked <- readRDS(file.path(p7_tables,"pif_rankings_all.rds"))
selection <- c("all","extreme")
effect_cut <- .25
age_groups <- c("all","training","holdout")

# 29p15.1  Relabel whole libraries, preserving shared promoters and partners ----
# A single genotype allocation applies to all rows. The final allocation
# assigns libraries 4–6 to mutants, matching the recorded labels.
change_by_assignment <- function(y) {
  means <- vapply(seq_len(nrow(allocations)),function(i)
    rowMeans(y[,allocations[i,],drop=FALSE]),numeric(nrow(y)))
  effects <- 2*(means-rowMeans(y))
  observed <- rowMeans(y[,4:6])-rowMeans(y[,1:3])
  stopifnot(all(allocations[nrow(allocations),]==4:6),
            max(abs(observed-effects[,ncol(effects)]))<1e-12)
  effects
}
print(allocations[c(1L,nrow(allocations)),])
fwrite(as.data.table(allocations),file.path(p7_tables,"pif_allocations.tsv"),sep="\t")
# A group's dispersion and fraction of negative estimates are distinct
# from the mean shift. Report every allocation as well as the observed
# estimate for each. The two-sided ranking includes equal imbalances.
describe_shift <- function(values,sites,below,above) {
  observed <- values[,ncol(values)]
  average <- colMeans(values)
  fraction <- colMeans(values<0)
  center <- tail(average,1L)
  imbalance <- abs(tail(fraction,1L)-.5)
  quantiles <- quantile(observed,c(.1,.25,.5,.75,.9),names=FALSE)
  data.table(n=length(observed),n_sites=uniqueN(sites),mean=center,p10=quantiles[1],p25=quantiles[2],
     median=quantiles[3],p75=quantiles[4],p90=quantiles[5],lower=sum(observed<0),higher=sum(observed>0),
     below_m025=sum(observed< -effect_cut),above_p025=sum(observed>effect_cut),
     all_mut_below=sum(below),all_mut_higher=sum(above),
     perm_mean_extreme=sum(abs(average)>=abs(center)-1e-10),
     perm_sign_extreme=sum(abs(fraction-.5)>=imbalance-1e-10),n_assignments=ncol(values))
}

# 29p15.2  Preserve both directions, including promoters with little response ----
# Higher H3K27me3 change and lower H3K27ac change each take the
# first position. The stronger subsets reuse the 29p13 thresholds.
summaries <- pairs <- draws <- list()
for (kind in panels) for (mark in c("ac_d","me3_d")) {
  options <- ranked[panel==kind & score==mark & keep==TRUE]
  first <- if (mark=="ac_d") options$low else options$high
  second <- if (mark=="ac_d") options$high else options$low
  chosen <- d[first]
  other <- d[second]
  trace <- cbind(chosen[,.(scope,cluster,chrom,key,id,ac_d,me3_d)],other_key=other$key,
                 other_id=other$id,panel=kind,score=mark)
  large <- if (mark=="me3_d") chosen$me3_d>1 else chosen$ac_d< -0.5
  for (stage in age_levels) {
    y <- log2(1+ice[first,"oe",stage,])-log2(1+ice[second,"oe",stage,])
    permutations <- change_by_assignment(y)
    draws[[paste(kind,mark,stage)]] <- permutations
    below <- pmax(y[,4],y[,5],y[,6])<pmin(y[,1],y[,2],y[,3])
    above <- pmin(y[,4],y[,5],y[,6])>pmax(y[,1],y[,2],y[,3])
    trace[,(stage):=rowMeans(y[,4:6])-rowMeans(y[,1:3])]
    trace[,(paste0(stage,c("_lower","_higher"))):=list(below,above)]
    for (group in age_groups) for (set in selection) {
      keep <- (group=="all" | chosen$scope==group) & (set=="all" | large)
      score <- describe_shift(permutations[keep,,drop=FALSE],chosen$id[keep],below[keep],above[keep])
      summaries[[paste(kind,mark,stage,group,set)]] <- cbind(panel=kind,score=mark,age=stage,
                                                            scope=group,selection=set,score)
    }
  }
  pairs[[paste(kind,mark)]] <- trace
}
result <- rbindlist(summaries)
print(result[scope=="all" & age=="adult",.(panel,score,selection,n,mean,lower,higher,
         all_mut_below,all_mut_higher,perm_mean_extreme,perm_sign_extreme)])
write_precise(result,file.path(p7_tables,"pif_variation.tsv"))
write_precise(rbindlist(pairs),file.path(p7_tables,"pif_variation_sites.tsv.gz"))
saveRDS(draws,file.path(p7_tables,"pif_allocation_effects.rds"))
cat("Saved per-promoter shifts and all balanced allocations in",p7_tables,"\n")
