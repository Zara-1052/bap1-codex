# 56_flanks/section_56fl02_known_preference.R
# Can a contribution of each kind be identified on the scale used here?
# Unit: one simulated CpG with known directional probabilities, repeated under genomic omissions.
# Inputs: 56g biochemical score matrices, PCG64 random word and chromosome assignments.
# Outputs: 56_flanks/tables/known_preference.tsv and flank_draws.rds.
# Working directory: research/R
# Rscript 56_flanks/section_56fl02_known_preference.R

source("56_flanks/flank_fits.R")
design <- readRDS(file.path(direction_tables,"flank_models.rds"))
np <- reticulate::import("numpy",convert=FALSE)
seed <- 140288L
n <- 100000L
generator <- np$random$default_rng(seed)

# 1. Each CpG receives a uniformly sampled sequence and a known
# contribution per unit of the additive and residual scores.
code <- array_from_file(generator$integers(0L,4096L,n))
components <- design$partition[,c("additive","residual")]
stopifnot(max(abs(colMeans(components)))<1e-10)
delta <- .07*components[code+1L,1]-.025*components[code+1L,2]
print(head(data.frame(code,components[code+1L,],delta)))
spread <- function(x) sqrt(colMeans((x-rep(colMeans(x),each=nrow(x)))^2))
print(spread(design$original))
print(spread(design$partition))

# 2. The gap in fractions is delta. The linear model in points
# should recover 7 and -2.5 for the full data and every deletion.
chrom1 <- array_from_file(generator$integers(1L,20L,n))
p <- cbind(.5+delta/2,.5-delta/2)
fit1 <- estimate_flanks(flank_words(code,p,chrom1),design,TRUE)
linear <- fit1[,"points",colnames(components)]
stopifnot(max(abs(linear[,1]-7),abs(linear[,2]+2.5))<1e-8)

# 3. This time delta is a difference on the natural log odds scale.
# Convert the fitted log2 values back before checking both targets.
chrom2 <- array_from_file(generator$integers(1L,20L,n))
probability <- cbind(plogis(.8+delta),rep(plogis(.8),n))
fit2 <- estimate_flanks(flank_words(code,probability,chrom2),design,TRUE)
conditional <- fit2[,"log2",colnames(components)]*log(2)
stopifnot(max(abs(conditional[,1]-.07),abs(conditional[,2]+.025))<1e-8)
estimates <- data.frame(omit=0:19,points_additive=linear[,1],points_residual=linear[,2],
                       ln_additive=conditional[,1],ln_residual=conditional[,2])
print(head(estimates))
saveRDS(data.frame(code,chrom1,chrom2),file.path(flank_tables,"flank_draws.rds"))
write_precise(estimates,file.path(flank_tables,"known_preference.tsv"))
cat("Saved simulated recovery in",flank_tables,"\n")
