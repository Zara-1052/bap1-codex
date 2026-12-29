# 29_marker/section_29m08_library_contrasts.R
# Are regional abundance differences consistent over libraries?
# Unit    A region-class contrast within a library, or its genotype change.
# Inputs  29m04 regions, 29m05 weights and draws, 29m07 sample densities.
# Outputs 29_marker/tables/marker_checked_initial_{libraries,effects}
#         or the separate 'all' extension with H2AK119ub.
# From research/R in mariner_env run
# Rscript 29_marker/section_29m08_library_contrasts.R

library(data.table)
setDTthreads(1L)
source("29_marker/whole_density.R")
out <- "29_marker/tables"
d <- fread(file.path(out,"marker_recovered.tsv.gz"),na.strings="NA")
weights <- fread(file.path(out,"marker_checked_calls_weights.tsv.gz"))
support <- fread(file.path(out,"marker_checked_calls_support.tsv"))
draws <- as.matrix(fread(file.path(out,"chromosome_draws.tsv.gz")))
stage <- match.arg(Sys.getenv("BAP1_MARKER_SET","initial"),c("initial","all"))
folder <- if (stage=="initial") out else "29_marker/extension"
profiles <- readRDS(file.path(folder,"whole_profiles.rds"))
prefix <- file.path(folder,paste0("marker_checked_",stage,"_"))

# 29m08.1  Distinguish strong signal at a few loci from a typical shift ----
# Compare the log2 ratio of weighted mean densities with the difference
# of weighted log2 densities. Only the latter adds 0.025 fragments per kb
# per million to each measurement before taking its logarithm.
info <- support[first=="gain" & other=="other" & population=="all" & method=="raw",..whole_keys]
selected <- comparison_rows(d,weights,info)
ac <- profiles$ac
y <- ac$rates$map30[selected$index,,drop=FALSE]
means <- crossprod(selected$w,y)
ratio <- log2(means[1L,]/means[2L,])
log_difference <- as.numeric(crossprod(selected$w[,1L]-selected$w[,2L],log2(y+.025)))
print(data.frame(library=ac$meta$key,condition=ac$meta$condition,ratio,log_difference))

# 29m08.2  Separate library and chromosome uncertainty ----
# In each genotype use a Student t interval over the observed library
# contrasts. For mutant minus control adjust for collection, adding sex
# when estimable. The resampled intervals hold the same libraries fixed.
print(ac$model$x)
one <- library_results(selected,ac,draws,"map30","ratio")
stopifnot(max(abs(one$libraries$contrast-ratio))<1e-10)
print(one$effects)
results <- abundance_contrasts(d,profiles,weights,support,draws)
write_precise(results$libraries,paste0(prefix,"libraries.tsv.gz"))
write_precise(results$effects,paste0(prefix,"effects.tsv"))
cat("Saved",nrow(results$libraries),"library contrasts and",nrow(results$effects),
    "abundance estimates in",folder,"\n")
