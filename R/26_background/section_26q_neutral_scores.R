# 26_background/section_26q_neutral_scores.R
# Do exact zero scores, interpolation and tied PC1 scores change a claim?
# Unit: a 25 kb PC1 row, all mapped 50 bp bins and each resulting effect.
# Inputs: 26j score sources, 26k counts and 26l registrations.
# Outputs: tables/compartment/precision/ with correction and sensitivities.
# Working directory: research/R
# Rscript 26_background/section_26q_neutral_scores.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("26_background/audit_regions.R")
source("26_background/domain_contrasts.R")
root <- file.path(peak_result_dir("26_background","tables"),"compartment")
out <- file.path(root,"precision")
dir.create(out,showWarnings=FALSE)
pc <- readRDS(file.path(root,"pc1.rds"))
cells <- readRDS(file.path(root,"territory.rds"))
study <- readRDS(file.path(root,"strata.rds"))
libs <- study$libraries
prob <- c(.2,.4,.6,.8)
print(pc[polarity!=integer_sign,.(chrom,start,ctrl,ctrl_milli,bins)])

# 26q.1  Reassign all scores after excluding an exact zero ----
# Three residual signs are artifacts of adding the rounded inputs as
# binary fractions. A score that is zero to the printed precision has no
# side. Recalculate the cuts after its removal. As a separate sensitivity,
# use integer sums for ties between all nonzero values as well.
scores <- function(x,convention) {
  p <- copy(x)
  if (convention=="neutral") p[ctrl_milli==0,ctrl:=0]
  if (convention=="integer_ties") p[,ctrl:=ctrl_milli]
  if (convention=="strict_mask") {
    # The sensitivity proposed in the early specification uses >50%.
    p[,`:=`(bins=0L,without_gap=0L)]
    area <- cells[cls>0L & !at_half & pc>0,
                  .(bins=sum(bins),without_gap=sum(bins[!gap])),by=pc]
    p[area,on="pc",`:=`(bins=i.bins,without_gap=i.without_gap)]
  }
  use <- p$ctrl!=0 & p$bins>0L
  cut_all <- cut_between(p$ctrl,prob)
  if (convention=="base_interpolation") cut_all <- quantile(p$ctrl,prob,type=7)
  cut_eligible <- cut_between(p$ctrl[use],prob)
  eligible <- cut_scores(p,p$bins,suffix="bins50")$upper
  no_gap <- cut_scores(p,p$without_gap,suffix="qt")$lower
  q <- rep(NA_integer_,nrow(p))
  q[use] <- findInterval(p$ctrl[use],cut_eligible)+1L
  data.table(pc=p$pc,chrom=p$chrom,start=p$start,ctrl=p$ctrl,polarity=sign(p$ctrl),
             bins50=eligible,bins25=q,qu=findInterval(p$ctrl,cut_all,left.open=TRUE)+1L,
             qt=no_gap,bins=p$bins,without_gap=p$without_gap)
}
variants <- c("historical","neutral","integer_ties","base_interpolation","strict_mask")
assignment <- setNames(lapply(variants,function(k)scores(pc,k)),variants)
fields <- c("bins50","bins25","qu","qt","polarity")
same <- function(a,b) (is.na(a)&is.na(b)) | (!is.na(a)&!is.na(b)&a==b)
for (col in fields) stopifnot(all(same(assignment$historical[[col]],pc[[col]])))
changed <- rbindlist(lapply(variants[-1L],function(k) {
  d <- assignment[[k]]
  rbindlist(lapply(fields,function(label) {
    ix <- !same(d[[label]],pc[[label]])
    if (!any(ix)) return(NULL)
    data.table(convention=k,field=label,pc=pc$pc[ix],chrom=pc$chrom[ix],start=pc$start[ix],
               original=pc[[label]][ix],updated=d[[label]][ix],readable_bins=pc$bins[ix])
  }))
}))
print(changed[,.(rows=.N,readable=sum(readable_bins)),by=.(convention,field)])
write_precise(changed,file.path(out,"changed_scores.tsv"))

# 26q.2  Keep rows distinct where a change would otherwise be hidden ----
# The 26l table intentionally combined PC1 rows assigned to the same
# groups. Return to the finer count cells before changing their groups.
all_counts <- do.call(cbind,lapply(unique(libs$library),function(id)
  readRDS(file.path(root,"counts",paste0(id,".rds")))$counts))
colnames(all_counts) <- libs$id
stopifnot(all(colSums(all_counts)==libs$n_unique))
stopifnot(identical(unname(all_counts[,libs$route=="full"]),unname(all_counts[,libs$route=="read1"])))
rules <- c("cls","ovl","db","ac","acpk","old_dist","gap","at_half","integer_sign")
regroup <- function(p,strict) {
  t <- cells[,..rules]
  for (field in fields) t[,(field):=c(NA_integer_,p[[field]])[cells$pc+1L]]
  if (strict) t[at_half==TRUE,cls:=0L]
  t[,bins:=cells$bins]
  t[,group:=.GRP,by=c(rules,fields)]
  count <- rowsum(all_counts,t$group,reorder=FALSE)
  domain <- t[,.(bins=sum(bins)),by=c("group",rules,fields)]
  stopifnot(all(domain$group==seq_len(nrow(domain))),all(colSums(count)==libs$n_unique))
  list(territory=domain,counts=count,libraries=libs)
}

# 26q.3  Carry every reassignment to the two domain calculations ----
# Repeat the full 26n grid and both verifier weight choices. The read-1
# and two-mate matrices are identical at every raw key in these 16 files.
# The earlier subset still differs, so keep it as a separate branch.
grid <- verifier <- alternatives <- list()
spec <- CJ(pc=c("bins50","bins25"),distance=c("primary","fine","incl_lt5","coarse"),
           use_sign=c(FALSE,TRUE))
routes <- c("half","full")
for (variant in variants) {
  cat("Recalculating",variant,"\n")
  data <- regroup(assignment[[variant]],variant=="strict_mask")
  for (i in seq_len(nrow(spec))) {
    rule <- spec[i]
    inputs <- match_cells(data,rule$pc,rule$distance,by_sign=rule$use_sign)
    for (conversion in routes) {
      design <- historical_units(libs,requested=conversion)
      delta <- within_strata(inputs,design,minimum=10L)
      result <- estimate_grid(delta,rule$use_sign)
      grid[[paste(variant,i,conversion)]] <- cbind(variant,conversion,qmode=rule$pc,dmode=rule$distance,
                       split=if (rule$use_sign) "sign" else "quintile",result)
    }
  }
  for (q in c("qu","qt","sign","qsign")) {
    design <- verified_units(libs)
    divide <- q %in% c("sign","qsign")
    if (divide) design <- design[assay %in% c("ub_adult","ring1b_half","ring1b_full")]
    cut <- switch(q,sign="none",qsign="qu",q)
    result <- recount(data,design,cut,divide)$contrasts
    verifier[[paste(variant,q)]] <- cbind(variant,mode=q,result)
  }
  # The post-freeze switching analysis uses the same grid as 26o. For
  # the zero-filled treatment restrict to cells ever seen in the assay.
  options <- fread(file.path(root,"comparisons/specifications.tsv"))
  for (i in seq_len(nrow(options))) {
    rule <- options[i]
    inputs <- match_cells(data,rule$pc,rule$distance)
    for (conversion in routes) {
      design <- historical_units(libs,requested=conversion,all_marks=FALSE)
      delta <- within_strata(inputs,design,pseudo=rule$pseudo,minimum=rule$minimum,
                             omit_zeros=rule$omit_zero,denominator="with_pc")
      if (rule$spec=="replica_but_zero_filled") {
        supported <- merge(inputs,design,by="id")[,.(seen=any(D>0L)&any(Q>0L)),by=.(assay,group)]
        delta <- merge(delta,supported,by=c("assay","group"))
        delta[seen==FALSE,keep:=FALSE]
      }
      result <- estimate_grid(delta,FALSE)[weights=="territory"]
      alternatives[[paste(variant,i,conversion)]] <- cbind(variant,conversion,spec=rule$spec,result)
    }
  }
}
differences <- function(results,by) {
  d <- rbindlist(results,use.names=TRUE)
  old <- d[variant=="historical",c(by,"value"),with=FALSE]
  setnames(old,"value","previous")
  stopifnot(!anyDuplicated(old,by=by))
  controls <- merge(d,old,by=by)
  stopifnot(nrow(controls)==nrow(d))
  controls[,`:=`(change=value-previous,sign_change=sign(value)!=sign(previous))]
  controls
}
keys <- c("assay","unit","weights","side")
grid_result <- differences(grid,c(keys,"conversion","qmode","dmode","split","estimator"))
check_result <- differences(verifier,c(keys,"mode"))
switch_result <- differences(alternatives,c(keys,"conversion","spec"))
overview <- function(x) x[,.(n=.N,max_abs=max(abs(change)),signs=sum(sign_change),over_003=sum(abs(change)>.03)),
                           by=variant]
summary <- rbindlist(list(grid=overview(grid_result),verifier=overview(check_result),
                     switched=overview(switch_result)),idcol="comparison")
print(summary)
write_precise(grid_result,file.path(out,"grid.tsv.gz"))
write_precise(check_result,file.path(out,"verifier.tsv.gz"))
write_precise(switch_result,file.path(out,"switched.tsv.gz"))
write_precise(summary,file.path(out,"effects.tsv"))
cat("Saved PC1 corrections and sensitivity comparisons in",out,"\n")
