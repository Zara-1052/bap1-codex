# 65_histones/06_development/section_65z_balance.R
# Which developmental peaks have comparable size, late ubiquitin
# density and H3K27 context in the other developmental group?
# Unit    One fixed measurement interval and its weight in a comparison.
# Inputs  65y3 sites and adult test opportunities.
# Outputs 65_histones/06_development/tables/{weight_sets.rds,coverage.tsv,
#         balance.tsv,matching_bins.tsv.gz}.
# From research/R in mariner_env run
# Rscript 65_histones/06_development/section_65z_balance.R

source("65_histones/06_development/fixed_contrasts.R")
source("31_panels/overlap_measures.R")
source("shared/precision.R")
out <- "65_histones/06_development/tables"
sites <- attach_opportunity(read.delim(file.path(out,"counts.tsv.gz")),
                           read.delim(file.path(out,"paired.tsv.gz")))
data.table::setDTthreads(1L)
# In every comparison the width and late concentration refer to the
# developmental parent, including the 401 bp subset. Form bins within
# the full or summit population before stratifying on context.
fields <- list(none=character(),marks="state",signal_width=c("late_density10","dp_length10"),
   joint=c("state","late_density10","dp_length10"),joint_fine=c("state","late_density20","dp_length20"),
   joint_chrom=c("chrom","state","late_density10","dp_length10"))
metrics <- c("dp_length","late_density","Conc_early","me3","ac","adult_window")
make_bins <- function(d) {
  x <- d[c("region","dev_id","chrom","group","state","Conc_early")]
  x$dp_length <- log2(d$width)
  x$late_density <- d$Conc_late-x$dp_length
  x$me3 <- as.numeric(d$state=="me3_only")
  x$ac <- as.numeric(d$state=="ac_only")
  x$adult_window <- as.numeric(d$adult_any)
  for (field in c("dp_length","late_density")) {
    v <- x[[field]]
    x[[paste0(field,"10")]] <- width_decile(v)-1L
    # As with the deciles, combine repeated cutpoints and include
    # equality in the lower bin. These are 20 equal-frequency groups.
    probability <- ((0:20)*.05*100)/100
    breaks <- unique(quantile(v,probability,type=7,names=FALSE))
    x[[paste0(field,"20")]] <- cut(v,breaks,include.lowest=TRUE,labels=FALSE)-1L
  }
  x
}
full <- subset(sites,region=="full")
summit <- subset(sites,region=="summit")
bins <- list(full=make_bins(full),summit=make_bins(summit))
write_precise(do.call(rbind,bins),file.path(out,"matching_bins.tsv.gz"))

# 1. For n group and m comparison rows in a shared stratum, assign
# each group observation m/(n+m), each other observation n/(n+m).
# The two totals equal nm/(n+m). An empty side contributes zero.
weights_for <- function(x,case,other,chosen) {
  stopifnot(!any(case & other),sum(case)>0,sum(other)>0)
  if (!length(chosen)) return(cbind(group=case/sum(case),others=other/sum(other)))
  strata <- as.integer(interaction(x[chosen],drop=TRUE,lex.order=TRUE))
  if (anyNA(strata)) {print(head(x[is.na(strata),])); stop("Missing matching covariate")}
  n <- tabulate(strata[case],max(strata))[strata]
  m <- tabulate(strata[other],max(strata))[strata]
  group <- case*m/pmax(1,n+m)
  others <- other*n/pmax(1,n+m)
  stopifnot(sum(group)>0,abs(sum(group)-sum(others))<1e-8)
  w <- cbind(group=group/sum(group),others=others/sum(others))
  stopifnot(max(abs(rowsum(w[,1]-w[,2],strata)))<1e-12)
  w
}
example <- group_masks(full,"dn")
loss <- weights_for(bins$full,example$group,example$others,fields$joint)
print(head(cbind(bins$full[c("dev_id","group","state","dp_length10","late_density10")],loss)))
cat("Developmental losses retained on shared support",sum(loss[,1]>0),"of",sum(example$group),"\n")
print(crossprod(loss,as.matrix(bins$full[metrics])))

# 2. Build a visible list of the study's specified comparisons.
# Reduced panels compare only the matched remapping subset. The
# primary library panel includes more context and resolution tests.
scenarios <- expand.grid(standardize=names(fields),contrast=c("up","dn","up_vs_dn"),
    scope=names(population_masks(full)),series=c("lab_six","lab_three","full_three"),
    region=c("full","summit"),stringsAsFactors=FALSE)
allowed <- with(scenarios,(scope=="all" | standardize %in% c("none","signal_width")) &
    (series=="lab_six" | (scope %in% c("all","ac_only","me3_only") & standardize %in% c("none","joint"))))
scenarios <- scenarios[allowed,c("region","series","scope","contrast","standardize")]
print(with(scenarios,table(series,scope)))

# 3. Save every weight along with effective sample size. The balance
# table reports actual weighted means of the continuous variables,
# which can still differ within a common decile.
comparison <- function(spec) {
  x <- bins[[spec$region]]
  d <- if (spec$region=="full") full else summit
  mask <- population_masks(d)[[spec$scope]]
  groups <- group_masks(d,spec$contrast)
  selected <- mask & groups$group
  other <- mask & groups$others
  w <- weights_for(x,selected,other,fields[[spec$standardize]])
  avg <- crossprod(w,as.matrix(x[metrics]))
  coverage <- data.frame(spec,n=sum(selected),ref_n=sum(other),used=sum(w[,1]>0),ref_used=sum(w[,2]>0),
           ess=1/sum(w[,1]^2),ref_ess=1/sum(w[,2]^2))
  balance <- data.frame(spec[rep(1L,length(metrics)),],field=metrics,
           group=avg[1,],others=avg[2,],difference=avg[1,]-avg[2,],row.names=NULL)
  list(coverage=coverage,balance=balance,weights=w)
}
results <- lapply(seq_len(nrow(scenarios)),function(i) comparison(scenarios[i,]))
coverage <- do.call(rbind,lapply(results,"[[","coverage"))
balance <- do.call(rbind,lapply(results,"[[","balance"))
print(subset(coverage,region=="full" & contrast=="dn" & scope=="all" & series=="lab_six"))
write_precise(coverage,file.path(out,"coverage.tsv"))
write_precise(balance,file.path(out,"balance.tsv"))
saveRDS(list(scenarios=scenarios,weights=lapply(results,"[[","weights"),
             ids=lapply(bins,"[[","dev_id")),file.path(out,"weight_sets.rds"))
cat("Saved",nrow(coverage),"comparisons and",nrow(balance),"balance checks in",out,"\n")
