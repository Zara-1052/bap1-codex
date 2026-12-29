# 61_state_mixture/section_61x_disjoint_age.R
# Are P4–7 and P14 effects separated only by reusing the same sites with opposite signs?
# Unit: one weighted high-minus-low panel per age, or one chromosome half.
# Inputs: 61w marker sets and library values, 61a sites, 61b counts and 61d profiles.
# Outputs: 61_state_mixture/tables/age_overlap.tsv and age_disjoint* tables and weights.
# Working directory: research/R
# Rscript 61_state_mixture/section_61x_disjoint_age.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/profile_matching.R")
source("61_state_mixture/age_markers.R")
out <- "61_state_mixture/tables"
elements <- readRDS(file.path(out,"elements.rds"))
anchor <- eligible_sites(elements,"main")$anchor
raw <- bulk_counts()
technical <- sequence_covariates(elements)
profiles <- setNames(lapply(c("F","M"),function(s)
  relative_signal(readRDS(file.path(out,paste0("profiles_",s,".rds"))),anchor)),c("F","M"))
original <- readRDS(file.path(out,"age_weights.rds"))
definitions <- read.delim(file.path(out,"age_markers.tsv.gz"))
values <- read.delim(file.path(out,"age_libraries.tsv.gz"))
ages <- c("P04P07diff","P14diff")
data.table::setDTthreads(1L)

# 1. A positive coefficient denotes a high-score element. Negative means
# comparison. Include every distant site in the weight correlation, even
# those omitted by both definitions.
signed_membership <- function(set) {
  weight <- numeric(nrow(elements))
  weight[set$a+1L] <- set$wa
  weight[set$b+1L] <- -set$wb
  stopifnot(!any(weight[!anchor]!=0))
  weight[anchor]
}
overlap <- list()
for (arm in c("F","M")) for (region in c("all","distal")) {
  for (rule in c("conditional","rank500","published")) {
    if (region=="distal" && rule=="published") next
    d <- subset(definitions,train==arm & subset==region & method==rule & bulk_test=="all" & assay=="end")
    ids <- d$fit[match(ages,d$step)]
    a <- signed_membership(original[[ids[1]]])
    b <- signed_membership(original[[ids[2]]])
    y <- subset(values,assay=="end")
    signals <- as.matrix(y[match(ids,y$fit),bulk_names])
    size <- function(x) length(x$a)+length(x$b)
    overlap[[length(overlap)+1L]] <- data.frame(train=arm,region=region,kind=rule,
      n_first=size(original[[ids[1]]]),n_second=size(original[[ids[2]]]),
      overlap=sum(a!=0 & b!=0),opposite=sum(a*b<0),weight_corr=cor(a,b),
      common_mass=.5*sum(pmin(abs(a),abs(b))),library_effect(signals[1,]-signals[2,]))
  }
}
overlap <- do.call(rbind,overlap)
print(subset(overlap,region=="all",select=c(train,kind,n_first,n_second,overlap,opposite,weight_corr,effect)))
write_precise(overlap,file.path(out,"age_overlap.tsv"))

# 2. Refitting on disjoint odd and even chromosomes removes that shared
# membership. Swap chromosome halves to expose a strong regional effect.
odd <- as.integer(sub("chr","",elements$chrom))%%2L==1L
results <- signals <- weights <- list()
for (train in c("F","M")) {
  test <- unname(held_out[train])
  profile <- profiles[[train]][,state_names]
  for (early_odd in c(FALSE,TRUE)) {
    meta <- data.frame(train=train,normal_test=test,early_half=if (early_odd) "odd" else "even")
    ratios <- list()
    for (age in ages) {
      allowed <- if (age==ages[1]) odd==early_odd else odd!=early_odd
      index <- which(anchor & allowed)
      selected <- age_states[[age]]
      sets <- age_tails(index,age_residual(index,profile,selected))
      i <- sets$i
      j <- sets$j
      fit <- conditional_weights(profile,technical,NULL,selected,i,j)
      reference <- profiles[[test]]
      normal <- log2(weighted_profile(fit$wa,reference[i,])/weighted_profile(fit$wb,reference[j,]))
      ratio <- log2(weighted_signal(fit$wa,raw[i,])/weighted_signal(fit$wb,raw[j,]))
      ratios[[age]] <- ratio
      results[[length(results)+1L]] <- data.frame(meta,target=age,n=length(i),fit$support,
        library_effect(ratio),t(normal))
      signals[[length(signals)+1L]] <- data.frame(meta,target=age,t(setNames(ratio,bulk_names)))
      id <- paste(train,test,meta$early_half,age,sep="/")
      weights[[id]] <- list(i=i-1L,j=j-1L,wi=fit$wa,wj=fit$wb)
    }
    results[[length(results)+1L]] <- data.frame(meta,target="difference",
      library_effect(ratios[[1]]-ratios[[2]]))
  }
}
results <- as.data.frame(data.table::rbindlist(results,fill=TRUE,use.names=TRUE))
print(subset(results,target=="difference",select=c(train,early_half,effect,lo,hi)))
write_precise(results,file.path(out,"age_disjoint.tsv"))
write_precise(do.call(rbind,signals),file.path(out,"age_disjoint_libraries.tsv"))
saveRDS(weights,file.path(out,"age_disjoint_weights.rds"))
cat("Saved original overlap and disjoint chromosome fits to",out,"\n")
