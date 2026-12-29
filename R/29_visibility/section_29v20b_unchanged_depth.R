# 29_visibility/section_29v20b_unchanged_depth.R
# Can a profile already at the target depth have a nonzero thinning effect?
# Unit    one run, reference, measurement and trial with unchanged coverage
# Inputs  29v12 depth draws and 29v20 estimates, library metadata and sample scores
# Outputs 29_visibility/corrected/ exact_no_change.tsv, depth_effects.tsv and depth_impact.tsv
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v20b_unchanged_depth.R

library(data.table)
setDTthreads(1L)
source("29_visibility/depth_age.R")
trials <- fread(file.path(out,"mask_subset_trials.tsv"))
meta <- fread(file.path(out,"subset_records.tsv"))
previous <- fread(file.path(out,"mask_subset_effects.tsv"))
samples <- fread(file.path(out,"mask_subset_samples.tsv.gz"))
thin <- readRDS(file.path(out,"subset_draws.rds"))
raw <- fread(file.path(out,"mask_subset_counts.tsv.gz"))
dest <- "29_visibility/corrected"
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
fields <- c("region","measurement","reference","driver","depth")

# 29v20b.1  The minimum-depth library keeps every observation ----
# The historical center formulas use log2(a)-log2(b) and
# log2(a/b). Some share formulas multiply by 100 before summing
# and some afterwards. These are algebraically identical, but
# their computer values can differ in the last few bits.
unchanged <- unique(trials[passed==used,.(key,reference)])
stopifnot(nrow(unchanged)==1L)
id <- unchanged$key
ref <- unchanged$reference
source <- raw[[paste0(id,"_",ref)]]
draws <- thin[[ref]][,id,]
stopifnot(all(draws==source))
cat(id,ref,nrow(draws),"regions identical in all",ncol(draws),"thinnings\n")
fixed <- samples[run==id & reference==ref & depth=="thin_minus_recorded"]
stopifnot(nrow(fixed)>0L,max(abs(fixed$score))<1e-9)
fixed[,exact:=0]
write_precise(fixed,file.path(dest,"exact_no_change.tsv"))

# 29v20b.2  Re-estimate only the affected contrasts with an exact zero ----
# Keep this run in the adult model. It has the same design row,
# a sample size of one library and a thinning difference of zero.
consider <- samples[reference==ref & depth=="thin_minus_recorded"]
consider[run==id,score:=0]
profiles <- split(consider,by=fields)
results <- lapply(profiles,function(d) {
  key <- d[1L,..fields]
  wide <- dcast(d,run~trial,value.var="score")
  columns <- as.character(seq_len(ncol(draws))-1L)
  y <- as.matrix(wide[match(meta$key,run),..columns])
  stopifnot(!anyNA(y))
  depth_summary(list(value=y,boot=NULL),meta,key)$effects
})
corrected <- rbindlist(results)
before <- previous[reference==ref & depth=="thin_minus_recorded"]
impact <- merge(before,corrected,by=c(fields,"age"),suffixes=c("_before","_after"))
stopifnot(nrow(impact)==nrow(before))
impact[,delta:=estimate_after-estimate_before]
impact[,interval_changed:=(low_before>0)!=(low_after>0) | (high_before<0)!=(high_after<0)]
print(impact[,.(contrasts=.N,largest=max(abs(delta)),signs=sum(sign(estimate_before)!=sign(estimate_after)),
             intervals=sum(interval_changed))])
write_precise(corrected,file.path(dest,"depth_effects.tsv"))
write_precise(impact,file.path(dest,"depth_impact.tsv"))
cat("Saved exact no-change measurements and affected effects in",dest,"\n")
