# 62_mixture_critique/section_62v_sampling_panels.R
# Why do the 5mCG and 5hmCG contributions look similar in the small sample?
# Unit    A CpG in one adult pair, P12 selection and probability sample.
# Inputs  53d and 56a sequence panel, 57a and 58c paired strand counts, 01 donor key.
# Outputs 62_mixture_critique/tables/sampling_{support,panels}.tsv, sampling_sites.tsv.gz,
#         sampling_membership.rds and sampling_fits.rds.
# From research/R in mariner_env run   Rscript 62_mixture_critique/section_62v_sampling_panels.R

suppressPackageStartupMessages(library(dplyr))
source("62_mixture_critique/pool_strands.R")
source("62_mixture_critique/strand_arithmetic.R")
destination <- Sys.getenv("DNA_SAMPLING_OUTPUT",out)
dir.create(destination,recursive=TRUE,showWarnings=FALSE)
seed <- 3147592L
parts <- 30L
data <- paired_strands()
panel <- data$panel
if (Sys.getenv("DNA_SCORE_ORDER","R")=="historical") {
  data$design <- ordered_design(panel)
  cat("Using the original numerical order for orientation scores\n")
}

# 1. The 15% target draw was made only among normal age tails.
# The separate 0.5% draw sampled eligible sites regardless of age.
# A CpG can belong to both. Assign a single new partition per site
# before applying any pool- or screen-specific coverage condition.
np <- reticulate::import("numpy",convert=FALSE)
random <- np$random$default_rng(seed)
partition <- as.integer(array_from_file(random$integers(parts,size=nrow(panel))))
sites <- data.frame(site=seq_len(nrow(panel)),panel[1:7],partition)
print(table(target=sites$tail,uniform=sites$background))
draws <- list(target=sites$tail,uniform=sites$background,
              target_only=sites$tail & !sites$background,
              uniform_only=sites$background & !sites$tail)
for (j in 0:(parts-1L)) draws[[paste0("partition",j)]] <- sites$tail & partition==j
stopifnot(all(Reduce("+",draws[-(1:4)])==sites$tail),
          !any(draws$target_only & draws$uniform_only))
write_precise(sites,file.path(destination,"sampling_sites.tsv.gz"))

# 2. Hold the control assignment and required depth fixed between
# target and uniform sites. The test always uses the other adult batch.
jobs <- data.frame(pair=rep(pair_keys,each=2),early=rep(1:2,4))
jobs$screen <- paste0(jobs$early,3L-as.integer(substr(jobs$pair,2,2)))
depths <- setNames(lapply(pair_keys,function(pair) pair_depth(data,pair)),pair_keys)
print(jobs)
panel_sites <- function(take,job) {
  gain <- panel[[paste0("gain",job$screen)]]
  measurable <- depths[[job$pair]]$both>=1L
  use <- which(take & gain & measurable)
  counts <- data.frame(drawn=sum(take),gain=sum(take & gain),measured=length(use),
                       excluded_depth=sum(take & gain & !measurable))
  list(sites=use,counts=counts)
}

# 3. For the same covered CpGs subtract control from mutant on each
# strand, then subtract minus from plus. M minus H asks if one
# contribution falls more. T also includes untyped modified calls.
sampling_response <- function(key,ids) {
  y <- paired_response(data,key,ids,"pool")
  cbind(y,M_minus_H=y[,"M"]-y[,"H"],M_minus_halfT=y[,"M"]-.5*y[,"T"])
}
example <- panel_sites(draws$uniform,jobs[1,])
first <- example$sites
print(example$counts)
response <- sampling_response("F1",first)
print(head(cbind(sites[first,1:4],A=data$design[first,"A"],response)))
print(lm.fit(data$design[first,],response)$coefficients["A",])

# 4. Estimate all six responses by one common seven-column design.
# Refit 19 more times after removing each autosome, retaining these
# paired omissions to propagate uncertainty through the later averages.
members <- fits <- support <- denominators <- list()
for (label in names(draws)) {
  for (i in seq_len(nrow(jobs))) {
    job <- jobs[i,]
    selection <- panel_sites(draws[[label]],job)
    ids <- selection$sites
    values <- sampling_response(job$pair,ids)
    fit <- strand_fit(data$design[ids,],values,data$chrom[ids],check=TRUE)
    tag <- paste(label,job$pair,job$screen,sep="_")
    members[[tag]] <- ids
    fits[[tag]] <- fit
    spec <- data.frame(sample=label,pair=job$pair,screen=job$screen)
    support[[tag]] <- data.frame(spec,n=length(ids),t(fit["full","A",]),row.names=NULL)
    denominators[[tag]] <- data.frame(spec,selection$counts)
  }
  cat(label,"eight fits and paired autosome omissions complete\n")
}
support <- bind_rows(support)
counts <- bind_rows(denominators)
stopifnot(!anyDuplicated(support[1:3]),all(support$n==counts$measured))
print(head(support))
saveRDS(members,file.path(destination,"sampling_membership.rds"))
saveRDS(fits,file.path(destination,"sampling_fits.rds"))
write_precise(support,file.path(destination,"sampling_support.tsv"))
write_precise(counts,file.path(destination,"sampling_panels.tsv"))
cat("Saved",nrow(support),"paired fits with",sum(support$n),"site contributions in",destination,"\n")
