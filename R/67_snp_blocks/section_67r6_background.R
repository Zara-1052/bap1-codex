# 67_snp_blocks/section_67r6_background.R
# Can mappability or a shared background profile explain the reproducible H2AK119ub map?
# Unit    A supported autosomal megabase in each disjoint pair of dates.
# Inputs  67r4 masked maps, library totals and regional depth proxies.
# Outputs 67_snp_blocks/redteam/{claim3_background_model.tsv,background_fits.rds,quality_correlations.tsv}.
# From research/R run   Rscript 67_snp_blocks/section_67r6_background.R

source("shared/precision.R")
source("67_snp_blocks/review_maps.R")
out <- Sys.getenv("REDTEAM_MAP_FOLDER","67_snp_blocks/redteam")
data.table::setDTthreads(1L)
input <- readRDS(file.path(out,"map_inputs.rds"))
maps <- readRDS(file.path(out,"date_maps.rds"))
metadata <- input$metadata
keep <- input$keep
measure <- read_review(file.path(out,"other_maps.tsv.gz"))
quality <- read_review(file.path(out,"background.tsv.gz"))
dates <- colnames(maps$ub)
stopifnot(identical(mb_key(measure),mb_key(quality)))

# 1. The first comparison pools low-MAPQ occurrences over all 37
# libraries. The genotype contrast in the proxy uses H2AK119ub only.
quality_cor <- data.frame(comparison=c("rank_lowq_vs_ub","mean_proxy_vs_ub"),
   r=c(cor(measure$ub,measure$lowq_frac,method="spearman"),cor(measure$ub,measure$cnv_proxy)))
print(quality_cor)
dates_cor <- do.call(rbind,lapply(combn(dates,2,simplify=FALSE),function(pair) {
  data.frame(comparison=paste(pair,collapse=" versus "),r=cor(quality[[pair[1]]],quality[[pair[2]]]))
}))
write_precise(rbind(quality_cor,dates_cor),file.path(out,"quality_correlations.tsv"))

# 2. Divide quiet counts by total readable counts and by the amount of
# unmasked quiet sequence. The reference density for H2AK119ub uses only
# controls. The background marks pool both genotypes across all dates.
density <- function(mark,controls=FALSE) {
  ids <- metadata$srr[metadata$mark==mark & (!controls | metadata$genotype=="ctrl")]
  total <- rowSums(input$counts$quiet_excl[keep,ids,drop=FALSE])
  log2((total+1)/sum(input$totals[ids])/input$support$quiet_excl_bp[keep])
}
features <- data.frame(ctrl_ub=density("H2AK119ubLate",TRUE),k4_bg=density("H3K4me3"),
   me1=density("H3K27me1Late"),ac=density("H3K27acLate"),lowq=log2(measure$lowq_frac+1e-4),
   readable=log2(input$support$readable_bp[keep]/1e6+1e-3))
features$difference <- features$ctrl_ub-features$k4_bg
write_precise(cbind(measure[1:2],features),file.path(out,"density_features.tsv.gz"))
print(head(features))

# 3. A continuous term and five one-sided cubic terms model each
# predictor. The difference's linear term is redundant when both of
# its source terms are present. Report rank, compare fitted values and
# avoid interpreting coefficients of the dependent columns separately.
knots <- lapply(features,quantile,probs=(1:5)/6,names=FALSE)
basis <- function(field) {
  x <- features[[field]]
  hinges <- outer(x,knots[[field]],"-")
  hinges[hinges<0] <- 0
  d <- cbind(x,hinges^3)
  colnames(d) <- paste0(field,"_",0:5)
  d
}
predictors <- list("ctrl_ub only"="ctrl_ub",
  "+k4 background"=c("ctrl_ub","k4_bg","difference"),
  "+k4 +lowq +readable"=c("ctrl_ub","k4_bg","lowq","readable","difference"),
  "+all marks +lowq +readable"=c("ctrl_ub","k4_bg","me1","ac","lowq","readable","difference"))
patterns <- results <- list()
for (a in combn(dates,2L,simplify=FALSE)) {
  if (!dates[1] %in% a) next
  b <- setdiff(dates,a)
  first <- rowMeans(maps$ub[,a])
  second <- rowMeans(maps$ub[,b])
  for (name in names(predictors)) {
    design <- cbind(intercept=1,do.call(cbind,lapply(predictors[[name]],basis)))
    model <- lm.fit(design,cbind(first,second),tol=1e-12)
    r1 <- model$residuals[,1]
    r2 <- model$residuals[,2]
    index <- length(patterns)+1L
    patterns[[index]] <- list(X=design,rank=model$rank,ya=first,yb=second,ra=r1,rb=r2)
    # NumPy's standard deviation divided by n in the residual summary.
    pop_sd <- function(v) sqrt(mean((v-mean(v))^2))
    results[[index]] <- data.frame(pair_a=paste(a,collapse="+"),features=name,
      R2_a=1-var(r1)/var(first),R2_b=1-var(r2)/var(second),r_resid=cor(r1,r2),
      resid_sd=(pop_sd(r1)+pop_sd(r2))/2)
  }
}
fits <- do.call(rbind,results)
print(fits)
print(vapply(patterns,"[[",0L,"rank"))
saveRDS(patterns,file.path(out,"background_fits.rds"))
write_precise(fits,file.path(out,"claim3_background_model.tsv"))
cat("Saved",nrow(fits),"independent map comparisons in",out,"\n")
