# 29_residue/section_29re23_earlier_recounts.R
# Could the wrong GC window or earlier column names change the three-marker conclusion?
# Unit    one track linkage and one gene per independently reconstructed reassignment
# Inputs  29re20 metadata, 29re21 raw locations, 29re22 refits and the core FASTA
# Outputs 29_residue/historical/ earlier GC and metadata checks, refit estimates, changes and earlier header
# From research/R in mariner_env run
# Rscript 29_residue/section_29re23_earlier_recounts.R

# Historical reconstruction. Use 29re21–22 for the verified route.
library(data.table)
setDTthreads(1L)
source("29_residue/direct_refit.R")
out <- residue_root
dest <- "29_residue/historical"
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
panel <- readRDS(file.path(out,"recount_panel.rds"))
d <- copy(panel$d)
labels <- "29_k36/tables/k36_metadata.tsv"
genome <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10.fa")
final <- fread(file.path(out,"residue_refit_groups.tsv"))
partitions <- fread(file.path(out,"residue_refit_partitions.tsv"))
priors <- readRDS(file.path(out,"refit_split_weights.rds"))

# 29re23.1  The first source check looked up a method instead of the filename ----
# Inspect the actual pandas attribute type without invoking the
# plot accessor. Explicit column lookup returns the recorded path.
pd <- reticulate::import("pandas",convert=FALSE)
keys <- pd$read_csv(labels,sep="\t")$set_index("track")
tracks <- fread(labels)
catalog <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")
records <- lapply(seq_len(nrow(tracks)),function(i) {
  id <- tracks$track[i]
  position <- reticulate::py_to_r(keys$index$get_loc(id))
  row <- reticulate::py_get_item(keys$iloc,as.integer(position))
  # Bracket access in R is by explicit Python item here.
  value <- reticulate::py_to_r(reticulate::py_get_item(row,"plot"))
  attribute <- reticulate::py_get_attr(row,"plot")
  kind <- reticulate::py_to_r(reticulate::py_get_attr(reticulate::import_builtins(convert=FALSE)$type(attribute),"__name__"))
  file <- basename(catalog[track==id,path])
  data.table(track=id,attribute=kind,item=value,expected=file,matches=value==file)
})
lookup <- rbindlist(records)
stopifnot(all(lookup$matches))
write_precise(lookup,file.path(dest,"track_column.tsv"))
print(lookup[1:2,.(track,attribute,matches)])

# 29re23.2  Reproduce the second failure at the first sequence covariate ----
# This time the source averaged all 4,001 bases. The intended
# adjustment comes from the 1,001 bp near-summit measurement.
span <- GenomicRanges::GRanges(d$chrom,IRanges::IRanges(d$start+1L,d$end))
bases <- Rsamtools::scanFa(genome,param=span)
whole <- as.numeric(Biostrings::letterFrequency(bases,"GC"))/4001
audit <- d[,.(landmark,gc_near=gc,gc_full=whole,change=whole-gc)]
print(audit[which.max(abs(change))])
write_precise(audit,file.path(dest,"gc_width.tsv"))
d[,gc:=whole]
for (mark in c("ac","ub","atac")) {
  n <- if (mark=="ac") 5L else 6L
  first <- rowMeans(d[,paste0(mark,"_ctrl_",1:n),with=FALSE])
  d[,(paste0(mark,"_c")):=first]
  if (mark!="atac") d[,(paste0(mark,"_d")):=rowMeans(d[,paste0(mark,"_mut_",1:n),with=FALSE])-first]
}

# 29re23.3  Quantify the effect had the incorrect context passed the check ----
# The original verification stopped before any of these fits.
# Keep the counterfactual separate from every published outcome.
weights <- array(0,dim(priors))
impact <- copy(partitions)
for (i in seq_len(nrow(panel$plans))) {
  a <- direct_profile(panel$di,panel$tri,panel$me1,panel$plans[i])
  w <- direct_weights(d,a)
  values <- direct_age(w,panel$counts,panel$meta)
  weights[,,i] <- w
  impact[i,c("early","adult","age"):=as.list(values$estimate)]
}
alternative <- summarize_refit(weights,impact,d,panel$counts,panel$meta,panel$loss)
comparison <- merge(final,alternative$effects,by=c("group","age"),suffixes=c("_verified","_full_gc"))
comparison[,change:=estimate_full_gc-estimate_verified]
comparison[,decision_changed:=(low_verified>0)!=(low_full_gc>0) | (high_verified<0)!=(high_full_gc<0)]
print(comparison[,.(group,age,estimate_verified,estimate_full_gc,change,decision_changed)])
write_precise(comparison,file.path(dest,"gc_effects.tsv"))
write_precise(alternative$weights,file.path(dest,"gc_weights.tsv"))
write_precise(data.table(split=partitions$split,early=impact$early-partitions$early,
        adult=impact$adult-partitions$adult,age=impact$age-partitions$age,
        max_weight_change=apply(abs(priors-weights),3L,max)),file.path(dest,"gc_partitions.tsv"))

# In the first successful refit R auto-renamed the duplicate
# second high column. Only the count headings changed afterwards.
old <- copy(final)
setnames(old,c("n_high","n_other"),c("high.1","other"))
write_precise(old,file.path(dest,"first_groups.tsv"))
cat("Saved independent diagnostic variants in",dest,"\n")
