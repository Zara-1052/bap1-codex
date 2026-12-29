# 61_state_mixture/section_61s_projection_transfer.R
# Are known normal transfers recovered across atlas series and after control calibration?
# Unit: an atlas element with a simulated response, or a pair of calibration controls.
# Inputs: 61a sites, 61b counts, 61d normal profiles and projection helpers from 61r.
# Outputs: 61_state_mixture/tables/projection_transfer.tsv and projection_calibrated.tsv.
# Working directory: research/R
# Rscript 61_state_mixture/section_61s_projection_transfer.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/shared_projection.R")
out <- "61_state_mixture/tables"
elements <- readRDS(file.path(out,"elements.rds"))
panels <- readRDS(file.path(out,"panels.rds"))
raw <- bulk_counts()
counts <- setNames(lapply(series,function(s) readRDS(file.path(out,paste0("profiles_",s,".rds")))),series)
sites <- projection_sites(elements,panels,"main")
anchor <- eligible_sites(elements,"main")$anchor
relative <- function(x) sweep(x,2,colMeans(x[anchor,]),"/")
normal <- lapply(counts,relative)
data.table::setDTthreads(1L)

# 1. Start with a known shift out of mature granule signal in the test
# reference. Fit it using profiles from the other series. The last donor is
# an empirical mixture of the ten other mature states in the test sample.
pooled_others <- function(sex) {
  levels <- colSums(counts[[sex]][anchor,other_states])
  as.numeric(normal[[sex]][,other_states]%*%(levels/sum(levels)))
}
transfers <- list()
for (train in c("F","M")) {
  test <- unname(held_out[train])
  values <- normal[[test]][,state_names]
  change <- cbind(values[,-1L],pooled_others=pooled_others(test))-values[,"P63mat"]
  for (group in names(sites)) {
    i <- sites[[group]]
    for (basis in c("granule","states","fine")) {
      x <- normal[[train]][i,bases[[basis]]]
      fit <- project_covariance(population_covariance(cbind(x,change[i,])),ncol(change))
      transfers[[length(transfers)+1L]] <- data.frame(train=train,test=test,group=group,basis=basis,
        n=length(i),contrast=colnames(change),total=diag(fit$full),in_span=diag(fit$projected),
        fraction=diag(fit$projected)/diag(fit$full),row.names=NULL)
    }
  }
}
transfers <- do.call(rbind,transfers)
print(subset(transfers,group=="whole" & basis=="states" & contrast %in% c("P14diff","P14mat","Purkinje")))
write_precise(transfers,file.path(out,"projection_transfer.tsv"))

# 2. Use one March control and one July control to calibrate site recovery.
# They do not contribute to the test contrasts. Infinite prior leaves the
# reference unchanged while omitting those same two controls.
signal <- relative(raw)
profiles <- normal$both[,state_names]
adult <- .9*profiles[,"P63mat"]+.1*pooled_others("both")
adjusted <- list()
for (march in which(batch=="March" & !mutant)) for (july in which(batch=="July" & !mutant)) {
  removed <- c(march,july)
  observed <- rowMeans(signal[,removed])
  for (prior in c(.25,1,Inf)) {
    scale <- if (is.infinite(prior)) rep(1,nrow(profiles)) else (observed+prior)/(adult+prior)
    measurements <- cbind(profiles*scale,signal)
    for (group in names(sites)) {
      i <- sites[[group]]
      fit <- project_covariance(population_covariance(measurements[i,]))
      adjusted[[length(adjusted)+1L]] <- data.frame(group=group,prior=prior,n=length(i),
        old=bulk_names[march],new=bulk_names[july],projected_signal(fit,removed))
    }
  }
}
adjusted <- do.call(rbind,adjusted)
print(aggregate(cbind(fraction,control_fraction)~prior,subset(adjusted,group=="whole"),mean))
write_precise(adjusted,file.path(out,"projection_calibrated.tsv"))
cat(nrow(transfers),"transfers and",nrow(adjusted),"calibrations saved to",out,"\n")
