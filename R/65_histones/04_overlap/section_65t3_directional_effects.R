# 65_histones/04_overlap/section_65t3_directional_effects.R
# Do ATAC gains hit more H2AK119ub gains than losses? How does
# that comparison change among sites tested in both assays?
# Unit    One tested query peak within a specified comparison population.
# Inputs  65t2 directional memberships and chromosome draws.
# Outputs 65_histones/04_overlap/tables/{effects,paired_difference,
#         continuous}.tsv, width_bins.rds and matched_strata.tsv.gz.
# From research/R in mariner_env run
# Rscript 65_histones/04_overlap/section_65t3_directional_effects.R

source("65_histones/04_overlap/overlap_effects.R")
source("shared/precision.R")
out <- "65_histones/04_overlap/tables"
links <- readRDS(file.path(out,"links.rds"))
weights <- readRDS(file.path(out,"bootstrap.rds"))
data.table::setDTthreads(1L)

# 1. Count each ATAC query once. A peak may overlap both signs.
# These are different questions from comparing each rate with the
# rates at all ATAC peaks that did not gain accessibility.
atac <- population(links$tables$adult_cap_ATAC_GenoLate,"all")
selected <- atac$label=="up"
print(with(atac[selected,],table(gain,loss)))
print(within_query(atac,selected,weights))
bin <- width_strata(atac)
positive <- effect(atac,selected,atac$gain,bin,weights)
negative <- effect(atac,selected,atac$loss,bin,weights)
print(rbind(gain=positive$summary,loss=negative$summary))
print(head(positive$strata))

# 2. Preserve the signed, unthresholded Fold of the assigned partner.
# A higher chance of a significant loss can coexist with a positive
# median across the entire group of developmental loss sites.
partner_effect <- function(d,label) {
  partner <- d[d$label==label,]
  q <- unname(quantile(partner$partner_Fold,c(.25,.5,.75),type=7))
  data.frame(direction=label,n=nrow(partner),median=q[2],q25=q[1],q75=q[3],
       pos=sum(partner$partner_Fold>0),neg=sum(partner$partner_Fold<0),
       sig_up=sum(partner$partner_label=="up"),sig_dn=sum(partner$partner_label=="dn"))
}

# 3. Repeat the same four outcomes on each eligible population.
# Preserve the chromosome and width assignments for later inspection.
compare <- function(x,pop) {
  d <- population(x,pop)
  bin <- width_strata(d)
  tags <- data.frame(d[1,c("series","geometry","query","target")],population=pop)
  comparisons <- rates <- strata <- list()
  for (direction in c("up","dn")) {
    case <- d$label==direction
    rates[[direction]] <- data.frame(tags,direction,within_query(d,case,weights))
    for (response in c("up","dn")) {
      hit <- if (response=="up") d$gain else d$loss
      result <- effect(d,case,hit,bin,weights)
      key <- paste(direction,response)
      comparisons[[key]] <- data.frame(tags,direction,response,result$summary)
      strata[[key]] <- data.frame(tags[rep(1L,nrow(result$strata)),],direction,response,result$strata)
    }
  }
  list(bins=data.frame(row=d$row,bin),comparisons=do.call(rbind,comparisons),
       rates=do.call(rbind,rates),strata=do.call(rbind,strata))
}
results <- continuous <- list()
for (name in names(links$tables)) {
  x <- links$tables[[name]]
  choices <- if (links$primary[[name]]) c("all","target","reciprocal") else c("all","reciprocal")
  for (pop in choices) results[[paste(name,pop,sep="_")]] <- compare(x,pop)
  paired <- population(x,"reciprocal")
  folded <- do.call(rbind,lapply(c("up","dn","other"),function(label) partner_effect(paired,label)))
  continuous[[name]] <- cbind(x[rep(1L,3L),c("series","geometry","query","target")],folded)
}
effects <- do.call(rbind,lapply(results,"[[","comparisons"))
rates <- do.call(rbind,lapply(results,"[[","rates"))
folds <- do.call(rbind,continuous)
strata <- do.call(rbind,lapply(results,"[[","strata"))
print(subset(effects,query=="Dev" & target=="GenoLate" & direction=="dn" & response=="dn",
     c(geometry,population,hits,n,ref_hits,ref_n,log2OR,low,high)))
stopifnot(all(is.finite(effects$matched_difference_pp)),!anyNA(effects))
write_precise(effects,file.path(out,"effects.tsv"))
write_precise(rates,file.path(out,"paired_difference.tsv"))
write_precise(folds,file.path(out,"continuous.tsv"))
write_precise(strata,file.path(out,"matched_strata.tsv.gz"))
saveRDS(lapply(results,"[[","bins"),file.path(out,"width_bins.rds"))
cat("Saved",nrow(effects),"effects and",nrow(rates),"within-query comparisons in",out,"\n")
