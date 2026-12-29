# 26_igg/section_26ac_quiet_shape.R
# Do local changes in quiet H2AK119ub look like regional variation
# in the IgG density? How much variation persists after adjustment?
# Unit: a 1 Mb quiet region, measured on two disjoint date pairs.
# Inputs: 26ab regional integrals, 26z genome-wide class totals,
# 22e library totals and 26c regional H2AK119ub fragment counts.
# Outputs: tables/spatial/ quiet shapes, masks, all predictor values
# and fitted curves per split, correlations and holdout summaries.
# Working directory: research/R
# Rscript 26_igg/section_26ac_quiet_shape.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("26_igg/trend.R")
root <- "26_igg/tables"
out <- file.path(root,"spatial")
area <- fread(file.path(out,"mb_table.tsv.gz"))
classes <- fread(file.path(root,"classes/class_shares.tsv"))
map <- fread("26_background/tables/maps/regional_maps_1mb_by_date.tsv.gz",
       colClasses=list(character="date"))[mark=="H2AK119ubLate"]
libs <- fread("22_ubiquitin/tables/library_shares.tsv",colClasses=list(character="date"))[
                        mark=="H2AK119ubLate" & genotype=="ctrl"]
dates <- sort(unique(map$date))
igg <- paste0("IgGnegCtrl",1:2)
control <- paste0("H2AK119ubCtrl",1:6)
mutant <- paste0("H2AK119ubMut",1:6)
measurements <- c(igg,control,mutant)
key <- c("chrom","mb")
stopifnot(length(dates)==4L,!anyDuplicated(map,by=c(key,"date")))

# 26ac.1  Require enough quiet territory and complete observations ----
# The two studies excluded Cre and laboratory blacklist regions by
# chromosome. Expose any rows that fail the shared-area criterion.
locations <- unique(map[,.(chrom,mb,quiet_from_map=quiet_bp)])
locations <- merge(area[,.(chrom,mb,quiet_bp)],locations,by=key,all=TRUE)
values <- dcast(map,chrom+mb~date,value.var="lr")
counts <- dcast(map,chrom+mb~date,value.var="c")
observed <- values[,.(chrom,mb)]
observed$complete <- complete.cases(values[,..dates])
locations[observed,on=key,complete:=i.complete]
locations[,keep:=!is.na(quiet_bp) & quiet_bp>=200000L & !is.na(complete) & complete]
if(any(locations$quiet_bp!=locations$quiet_from_map,na.rm=TRUE)) {
  print(locations[quiet_bp!=quiet_from_map][1L])
  stop("The quiet areas disagree")
}
print(locations[, .N,by=.(keep,complete)])
write_precise(locations,file.path(out,"joined_masks.tsv"))
eligible <- locations[keep==TRUE,..key]
a <- area[eligible,on=key]
changes <- values[eligible,on=key]
fragments <- counts[eligible,on=key]
stopifnot(!anyNA(a),!anyNA(changes),!anyNA(fragments))
w <- as.matrix(changes[,..dates])
ctrl_counts <- as.matrix(fragments[,..dates])

# 26ac.2  Normalize the coverage in each quiet region by the total
# readable signal in that library. Scale by the regional fraction of
# available quiet bp. A value of one equals the entire library per
# unit of that quiet territory. The average need not be one.
totals <- classes[variant=="all_readable" & cls!="quiet",.(total=sum(signal)),by=track]
depth <- libs[,.(total=sum(readable_total)),by=date]
q <- a$quiet_bp/sum(a$quiet_bp)
shape <- copy(eligible)
for (name in measurements) {
  total <- totals[track==name,total]
  stopifnot(length(total)==1L)
  shape[,(name):=(a[[paste0("q_",name)]]/total)/q]
}
shape[,IgG_mean:=rowMeans(.SD),.SDcols=igg]
shape[,ub_cov_ctrl:=rowMeans(.SD),.SDcols=control]
shape[,ub_cov_mut:=rowMeans(.SD),.SDcols=mutant]
date_columns <- paste0("ub_frag_ctrl_",dates)
by_date <- sweep(ctrl_counts,2L,depth$total[match(dates,depth$date)],"/")/q
shape[,(date_columns):=as.data.table(by_date)]
shape[,ub_frag_ctrl:=rowMeans(by_date)]
shape[,ub_map:=rowMeans(w)]
shape[,IgG2_over_IgG1_log2:=log2(IgGnegCtrl2/IgGnegCtrl1)]
shape[,IgG2_over_IgG1_log2:=IgG2_over_IgG1_log2-median(IgG2_over_IgG1_log2)]
shape[,mean_rf:=a$mean_rf]
shape[,log2_r_igg:=log2(IgG_mean/ub_frag_ctrl)]
shape[,log2_r_terr:=log2(1/ub_frag_ctrl)]
stopifnot(all(is.finite(shape$log2_r_igg)))
write_precise(shape,file.path(out,"mb_shapes.tsv.gz"))
saveRDS(list(shape=shape,quiet_bp=a$quiet_bp,share=q,total_readable_bp=sum(area$readable_bp),
             map=w,ctrl=by_date,dates=dates),file.path(out,"shape_inputs.rds"))

# 26ac.3  Distinguish the log-scale correlations from rank comparisons ----
pairs <- data.table(first=c(igg[1L],"IgG_mean","IgG_mean","IgG_mean","IgG2_over_IgG1_log2",
       "ub_frag_ctrl","log2_r_igg","log2_r_terr","IgG_mean","ub_frag_ctrl","ub_frag_ctrl"),
    second=c(igg[2L],"ub_frag_ctrl","ub_cov_ctrl",rep("ub_map",5L),rep("mean_rf",2L),"ub_cov_ctrl"))
positive <- c(igg,"IgG_mean","ub_frag_ctrl","ub_cov_ctrl")
records <- rbindlist(lapply(seq_len(nrow(pairs)),function(i) {
  first <- pairs$first[i]
  second <- pairs$second[i]
  x <- shape[[first]]
  y <- shape[[second]]
  xl <- if(first %in% positive)log2(x) else x
  yl <- if(second %in% positive)log2(y) else y
  data.table(a=first,b=second,n=length(x),pearson_log_scale=cor(xl,yl),spearman=cor(x,y,method="spearman"))
}))
print(records)
write_precise(records,file.path(out,"mb_correlations.tsv"))
spread <- shape[,lapply(.SD,function(v)sd(log2(v))),.SDcols=c(igg,"ub_frag_ctrl")]
print(spread)
write_precise(spread,file.path(out,"quiet_spread.tsv"))

# 26ac.4  Predict the changes on A using the control density on B ----
# Swap the two halves and correlate the residuals. The second model
# uses IgG relative to the density. In the last model the two effects
# have separate spline terms. Comparisons are descriptive fits.
models <- diagnostics <- list()
log_igg <- log2(shape$IgG_mean)
for (A in combn(1:4,2L,simplify=FALSE)) {
  B <- setdiff(1:4,A)
  y_A <- rowMeans(w[,A])
  y_B <- rowMeans(w[,B])
  d_A <- log2(rowMeans(by_date[,A]))
  d_B <- log2(rowMeans(by_date[,B]))
  predictors <- list("territory_bg: log density"=list(d_B,d_A),
              "IgG_bg: log(IgG/density)"=list(log_igg-d_B,log_igg-d_A),
              "both: spline(density)+spline(IgG)"=list(cbind(d_B,log_igg),cbind(d_A,log_igg)))
  for (term in names(predictors)) {
    predictors_here <- predictors[[term]]
    fit_A <- background_trend(predictors_here[[1L]],y_A)
    fit_B <- background_trend(predictors_here[[2L]],y_B)
    label <- paste(dates[A],collapse="+")
    id <- paste(label,term)
    models[[id]] <- list(dates_A=dates[A],dates_B=dates[B],term=term,A=fit_A,B=fit_B)
    diagnostics[[id]] <- data.table(map_dates=label,predictor=term,R2_on_A=fit_A$r2,R2_on_B=fit_B$r2,
            r_residuals_A_vs_B=cor(fit_A$residuals,fit_B$residuals),r_raw_maps=cor(y_A,y_B),n=length(y_A))
  }
}
summary <- rbindlist(diagnostics)
# Keep one representative of each symmetric partition in the table.
report <- summary[startsWith(map_dates,dates[1L])]
print(report)
saveRDS(models,file.path(out,"quiet_models.rds"))
write_precise(summary,file.path(out,"both_orientations.tsv"))
write_precise(report,file.path(out,"mb_bchange_models.tsv"))
cat("Saved all region and disjoint-date model inputs in",out,"\n")
