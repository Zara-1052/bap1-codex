# 26_background/section_26h_compartment_density.R
# Is the quiet map reproducible after accounting for baseline density?
# Unit: a 1 Mb window measured on two separate pairs of dates.
# Inputs: 26c dated and mean maps, 33a oriented 25 kb PC1 table.
# Outputs: tables/maps/ PC1 profiles, quintiles, spline bases, fitted
# values and residual agreement over the three complementary splits.
# Working directory: research/R
# Rscript 26_background/section_26h_compartment_density.R

library(data.table)
setDTthreads(1L)
source("22_ubiquitin/paired_pc1.R")
source("shared/precision.R")
out <- "26_background/tables/maps"
map <- fread(file.path(out,"regional_maps_1mb_mean.tsv.gz"))
by_date <- fread(file.path(out,"regional_maps_1mb_by_date.tsv.gz"),
                 colClasses=list(character="date"))[mark=="H2AK119ubLate" & quiet_bp>=200000L]

# 26h.1  Join on chromosome and megabase, at most one PC1 mean per row ----
# Each 25 kb row contributes to the megabase containing its left edge.
# Use both complete and incomplete territories, as in the original fit.
fields <- c("adult_ctrl","adult_change","P13_ctrl","P13_change","ntss")
pc <- paired_compartments(c("chrom","start",fields))
pc[,mb:=start%/%1000000]
means <- pc[,.(adult_ctrl=mean(adult_ctrl,na.rm=TRUE),adult_change=mean(adult_change,na.rm=TRUE),
               P13_ctrl=mean(P13_ctrl,na.rm=TRUE),P13_change=mean(P13_change,na.rm=TRUE),
               ntss=sum(ntss,na.rm=TRUE)),by=.(chrom,mb)]
missing <- map[!means,on=c("chrom","mb")]
cat(nrow(missing),"windows lack a PC1 row\n")
d <- merge(map[,.(chrom,mb,ub_map=H2AK119ubLate,me1_map=H3K27me1Late)],means,by=c("chrom","mb"))
stopifnot(!anyDuplicated(d,by=c("chrom","mb")))
d[,q:=cut(adult_ctrl,quantile(adult_ctrl,seq(0,1,.2),na.rm=TRUE),
            include.lowest=TRUE,right=TRUE,labels=FALSE)-1L]
rho <- function(x,y) cor(x,y,method="spearman",use="complete.obs")
print(d[,lapply(.SD,function(z)rho(ub_map,z)),.SDcols=c(fields,"me1_map")])
pc_compare <- d[,.(n=.N,mean_map=mean(ub_map),rho_change=rho(ub_map,adult_change)),by=q][order(q)]
print(pc_compare)
write_precise(means,file.path(out,"pc_means.tsv"))
write_precise(d,file.path(out,"map_pc1.tsv"))
write_precise(pc_compare,file.path(out,"pc_strata.tsv"))

# 26h.2  Predict one pair of dates from control density on the other ----
# Use the specific truncated cubic basis of the original fit. It includes
# the intercept, the linear term and positive-part cubes at seven knots.
# Removing this trend tests a possible dependence on control intensity.
density_fit <- function(x,y) {
  knots <- quantile(x,(1:7)/8,names=FALSE)
  design <- cbind(1,x,vapply(knots,function(k)pmax(x-k,0)^3,numeric(length(x))))
  fit <- lm.fit(design,y,tol=max(dim(design))*.Machine$double.eps)
  stopifnot(fit$rank==ncol(design))
  list(knots=knots,design=design,coefficients=fit$coefficients,predicted=fit$fitted.values,
       residual=fit$residuals,r2=1-var(fit$residuals)/var(y))
}
values <- dcast(by_date,chrom+mb+quiet_bp~date,value.var="lr")
counts <- dcast(by_date,chrom+mb+quiet_bp~date,value.var="c")
stopifnot(identical(values[,1:3],counts[,1:3]),!anyNA(values),!anyNA(counts))
days <- sort(unique(by_date$date))
splits <- list()
results <- list()
for (left in combn(days,2,simplify=FALSE)) {
  right <- setdiff(days,left)
  a <- rowMeans(as.matrix(values[,..left]))
  b <- rowMeans(as.matrix(values[,..right]))
  density_a <- log2((rowSums(as.matrix(counts[,..left]))+1)/counts$quiet_bp)
  density_b <- log2((rowSums(as.matrix(counts[,..right]))+1)/counts$quiet_bp)
  model_a <- density_fit(density_b,a)
  model_b <- density_fit(density_a,b)
  id <- paste(left,collapse="+")
  splits[[id]] <- list(key=values[,1:3],dates_a=left,dates_b=right,a=model_a,b=model_b)
  results[[id]] <- data.table(map_dates=id,r_raw_maps=cor(a,b),R2_density_on_A=model_a$r2,
             R2_density_on_B=model_b$r2,r_residuals_A_vs_B=cor(model_a$residual,model_b$residual),
             n_bins=length(a))
}
# Paired assignments A vs B and B vs A compare identical observations.
# Keep one direction using the first date, retaining all six model objects.
six <- rbindlist(results)
unique_pairs <- six[startsWith(map_dates,days[1L])]
print(unique_pairs)
saveRDS(splits,file.path(out,"density_fits.rds"))
write_precise(unique_pairs,file.path(out,"map_density_residual.tsv"))
cat("Saved regional PC1 and residual estimates in",out,"\n")
