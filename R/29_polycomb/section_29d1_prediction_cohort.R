# 29_polycomb/section_29d1_prediction_cohort.R
# Can an H2AK119ub gain and its context forecast the local H3K27me3 response?
# Unit    one eligible H2AK119ub-gaining summit before complete-case selection
# Inputs  29b1–b3 signal and contextual annotation tables and 29b5 early mark alternatives
# Outputs 29_polycomb/tables/prediction/gain_inputs.rds, variants, eligible matched sites and exclusions
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29d1_prediction_cohort.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/active_loci.R")
out <- prediction_root
dir.create(out,showWarnings=FALSE,recursive=TRUE)

# 29d1.1  Include the held-out chromosomes now, label them explicitly ----
# Assemble the three distances for every eligible H2AK119ub gain.
# The model uses only gains whose summit lies in control acetylation.
# Keep other gains here for the implementation of the additional subsets.
local <- landmark_set(use="all")[direction=="gain"]
near <- landmark_set("ub","near",use="all")
flanks <- flank_table(use="all",fields=main_flank_fields(near))
gains <- predictor_values(local,near,flanks)
print(gains[,.(n=.N,active=sum(epi_ac),with_flanks=sum(epi_ac & f_adequate)),by=held])
print(gains[1:3,.(landmark,chrom,held,epi_ac,n_ub_c,ub_c,f_ub_c,me3_d,f_me3_d,focal_d)])
saveRDS(gains,file.path(out,"gain_inputs.rds"))

# 29d1.2  Keep the alternative measurements at the same positions ----
# The uncertain early assignments do not change which sites enter the
# models. A rescaled series can affect even the retained control tracks.
read_early <- function(window,indices,version,prefix="") {
  x <- readRDS(file.path(assign_root,paste0("means_ub_",window,".rds")))
  rows <- match(indices,x$row)
  stopifnot(!anyNA(rows))
  update <- x[[version]][rows]
  setnames(update,paste0(prefix,names(update)))
  update
}
for (version in identity_options[-1L]) {
  region <- rbindlist(lapply(autos,function(chr) {
    x <- readRDS(file.path(assign_root,paste0("means_k11_50_",chr,".rds")))
    cbind(data.table(landmark=x$landmark),x[[version]])
  }))
  index <- match(gains$landmark,region$landmark)
  stopifnot(!anyNA(index))
  far <- region[index,!"landmark"]
  setnames(far,paste0("f_",names(far)))
  updated <- cbind(data.table(landmark=gains$landmark),read_early("local",gains$row,version),
                   read_early("near",gains$row,version,"n_"),far)
  updated[,early_z_minus_zac:=float32(gains$e_z_c-e_zac_c)]
  keep <- intersect(names(updated),names(gains))
  stopifnot(!anyDuplicated(keep))
  saveRDS(updated[,..keep],file.path(out,paste0(version,"_fields.rds")))
  cat(version,"carried",length(keep)-1L,"potentially changed fields into the predictions\n")
}

# 29d1.3  Separate the matched population from the prediction population ----
# The first screen retains peaks with control H3K27me3. Later contrasts
# of acquisition require an initially unmarked peak with a common CpG.
eligible <- prediction_data()
complete <- complete.cases(eligible[,branch_inputs,with=FALSE])
eligible[,omitted:=fcase(epi_me3,"control H3K27me3",ncg==0L,"no common CpG",
                         !complete,"incomplete context",default="included")]
print(eligible[,.N,by=.(held,omitted)])
fwrite(eligible[,.(landmark,chrom,center,held,omitted)],file.path(out,"matched_eligibility.tsv.gz"),sep="\t")
matched <- balanced_sites()
stopifnot(identical(eligible[omitted=="included",landmark],matched$landmark))
print(matched[,.(n=.N,relative_new=sum(epi_me3_mut),ring_overlap=sum(ring_touched)),by=held])
saveRDS(matched,file.path(out,"matched_sites.rds"))
cat("Saved",nrow(gains),"gains and",nrow(matched),"matched candidates in",out,"\n")
