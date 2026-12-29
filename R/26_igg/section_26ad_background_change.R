# 26_igg/section_26ad_background_change.R
# Could a change only in the background fraction explain the mutant
# map, with the same specific-signal profile in both genotypes?
# Unit: a supported 1 Mb region and a pair of background fractions.
# Inputs: 26ac normalized profiles and 26ab regional coverage.
# Outputs: tables/spatial/ the full grid, predictions and four best
# parameter combinations, including the mappability sensitivity.
# Working directory: research/R
# Rscript 26_igg/section_26ad_background_change.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("26_igg/trend.R")
out <- "26_igg/tables/spatial"
data <- readRDS(file.path(out,"shape_inputs.rds"))
d <- data$shape
control <- d$ub_frag_ctrl*data$share
background <- list(IgG_mean=d$IgG_mean*data$share,territory=data$quiet_bp/data$total_readable_bp)
keep <- list(all=rep(TRUE,nrow(d)),mappable=d$ub_frag_ctrl>=.30)
mutant_grid <- seq(0,.999,length.out=200L)

# 26ad.1  The model cannot imply a negative specific component ----
# Let s be the H2AK119ub control share, g the background share.
# In every region s - b_ctrl*g must be nonnegative. One region where
# g/s is very high can constrain the fit for the entire genome.
limits <- rbindlist(lapply(names(background),function(name) {
  data.table(chrom=d$chrom,mb=d$mb,background=name,control,reference=background[[name]],
     fraction_limit=control/background[[name]],mappable=keep$mappable)
}))
print(limits[order(fraction_limit),head(.SD,3L),by=background])
write_precise(limits,file.path(out,"window_constraints.tsv.gz"))

# 26ad.2  Model a fraction change with a fixed specific-signal shape ----
# The mutant signal after subtraction of its own background scales by
# (1-b_mut)/(1-b_ctrl). Center predictions to the observed mean log ratio
# and choose the admissible grid point with the least squared error.
grids <- estimates <- predictions <- list()
for (population in names(keep)) for (name in names(background)) {
  included <- keep[[population]]
  r <- (background[[name]]/control)[included]
  observed <- d$ub_map[included]
  bound <- 1/max(r)
  control_grid <- seq(0,min(.999,bound),length.out=120L)
  grid <- CJ(b_ctrl=control_grid,b_mut=mutant_grid)
  error <- rep(NA_real_,nrow(grid))
  prediction <- function(b_ctrl,b_mut) {
    relative <- (1-b_mut)/(1-b_ctrl)
    z <- relative*(1-b_ctrl*r)+b_mut*r
    if (any(z<=0)) return(NULL)
    log_change <- log2(z)
    log_change-mean(log_change)+mean(observed)
  }
  for (j in seq_len(nrow(grid))) {
    predicted <- prediction(grid$b_ctrl[j],grid$b_mut[j])
    if(!is.null(predicted)) error[j] <- sum((observed-predicted)^2)
  }
  grid[,sse:=error]
  grid[,admissible:=is.finite(sse)]
  grid[,selected:=.I==which.min(sse)]
  best <- grid[selected==TRUE]
  stopifnot(nrow(best)==1L)
  fitted <- prediction(best$b_ctrl,best$b_mut)
  flex <- background_trend(log2(r),observed)
  id <- paste(population,name)
  grids[[id]] <- cbind(subset=population,background=name,grid)
  estimates[[id]] <- data.table(subset=population,background=name,b_ctrl=best$b_ctrl,b_mut=best$b_mut,
        R2=1-best$sse/sum((observed-mean(observed))^2),b_ctrl_max_allowed=bound,
        spline_R2_upper=flex$r2,n=length(observed))
  predictions[[id]] <- list(locations=d[included,.(chrom,mb)],g_over_s=r,
                       observations=observed,predicted=fitted,trend=flex)
}
selected <- rbindlist(estimates)
print(selected)
write_precise(rbindlist(grids),file.path(out,"background_search.tsv.gz"))
write_precise(selected,file.path(out,"mb_bchange_fit.tsv"))
saveRDS(predictions,file.path(out,"background_predictions.rds"))
cat("Saved the four fits, all model inputs and every grid decision in",out,"\n")
