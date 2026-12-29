# Rscript verification/contacts/check_97d1314.R from research/R
# Match each selected pair, omitted window, library and sample count.
# Preserve the 36 bounds of 2e-9 absolute plus 5.1e-11 relative for
# eleven-digit exports. Each Fieller root also obeys the inverted t test.
source("verification/contacts/compare.R")
path <- "97_contact_discussion/tables/early"
old <- "../investigations/architecture/results"
read <- function(name,root=path) fread(file.path(root,name),na.strings="NA")
checks <- list()
same <- function(x,y,stage,key,fields=names(y)) {
  whole <- names(y)[vapply(y,function(x) is.integer(x) || is.logical(x),TRUE)]
  check_columns(x,y,stage,key,fields,tolerance=2e-9,relative=5.1e-11,exact=whole)
}
candidates <- read("candidates.tsv")
balance <- read("balance.tsv")
alternatives <- read("alternatives.tsv.gz")
pairs <- read("pairs.tsv")
keys <- c("chrom","gain_idx","loss_idx")
checks$balance <- same(balance,read("match_balance.tsv",old)[form=="mid"],"matching diagnostics","metric")
prior <- read("matched.tsv.gz",old)[form=="mid"]
checks$pairs <- same(pairs,prior,"selected regions",keys,c("distance","gain_center","loss_center"))
# Compare across all possible same-chromosome candidates using the mean
# midpoint instead of the sum. Derive their standardized displacements.
p <- candidates[which(candidates$gain)]
q <- candidates[which(candidates$lose)]
opportunities <- merge(p,q,by="chrom",allow.cartesian=TRUE)
features <- c("logCpG","localCpG","midpoint")
z <- vapply(features,function(name) {
  delta <- opportunities[[paste0(name,".x")]]-opportunities[[paste0(name,".y")]]
  delta/sqrt(mean((candidates[[name]]-mean(candidates[[name]]))^2))
},numeric(nrow(opportunities)))
opportunities[,gain_idx:=idx.x]
opportunities[,loss_idx:=idx.y]
opportunities[,distance:=sqrt(rowSums(z^2))]
opportunities[,max_gap:=apply(abs(z),1,max)]
opportunities[,eligible:=max_gap<=.5]
opportunities[,selected:=!is.na(prior[.SD,on=keys,which=TRUE])]
checks$opportunities <- same(alternatives,opportunities,"midpoint calipers",keys,
                             c("distance","max_gap","eligible","selected"))
counts <- read("site_counts.tsv",old)
checks$support <- check_columns(candidates,counts[n_common>=100,.(idx,n_common)],
                                "DNA coverage eligibility","idx")
records <- read("measurements.tsv.gz")
samples <- read("samples.tsv")
expected <- read("matched_samples.tsv",old)[match=="mid" & mode=="value" &
        assay %in% samples$assay,.(assay,column,gain,loss,diff)]
checks$samples <- same(samples,expected,"library values",c("assay","column"))
checks$tracks <- check_columns(samples,read("matched_samples.tsv","36_architecture/tables")[
   match=="mid" & mode=="value" & assay %in% samples$assay,.(assay,column,track)],"track identity",
   c("assay","column"))
stopifnot(nrow(records)==nrow(samples)*nrow(pairs),!anyDuplicated(records,by=c("assay","track","pair")))
# Aggregate every measured pair by age and genotype and compare to the
# archived matched arm averages. The original group order was 0–3.
records[,group:=2L*(age=="adult")+(genotype=="mutant")]
by_pair <- records[,.(gain=mean(gain),loss=mean(loss)),by=.(assay,group,pair)]
dat <- merge(by_pair,pairs[,.(pair,gain_idx,loss_idx,chrom)],by="pair")
for (id in unique(samples$assay)) {
  z <- dat[assay==id]
  group_rows <- dcast(melt(z,id.vars=c("chrom","gain_idx","loss_idx","group"),
                 measure.vars=c("gain","loss")),chrom+gain_idx+loss_idx~variable+group,value.var="value")
  fields <- setdiff(names(group_rows),keys)
  setnames(group_rows,fields,paste(id,fields,sep="_"))
  checks[[id]] <- same(group_rows,prior,paste(id,"group means"),keys,names(group_rows))
}
ratios <- read("fieller.tsv")
reference <- read("development_ratios.tsv",old)[match=="mid",.(assay,age_c,age_m,ratio,lib_lo,lib_hi)]
checks$reported <- same(ratios[version=="reported"],reference,"eleven Fieller intervals","assay")
checks$unrounded <- same(ratios[version=="unrounded"],reference,"without the TSV handoff","assay")
difference <- merge(ratios[version=="reported"],ratios[version=="unrounded"],by="assay",
                    suffixes=c("_eleven","_full"))
comparison <- difference[,.(assay,ratio=ratio_eleven-ratio_full,lo=lib_lo_eleven-lib_lo_full,
                            hi=lib_hi_eleven-lib_hi_full)]
write_precise(comparison,"verification/contacts/97d14_precision.tsv")
for(edge in c("lib_lo","lib_hi")) {
  bound <- ratios[bounded==TRUE]
  root <- bound[[edge]]
  relative <- abs(bound$A*root^2+bound$B*root+bound$C)/pmax(1,abs(bound$C))
  stopifnot(max(relative)<1e-12)
}
write_comparisons(checks,"97d1314.tsv")
