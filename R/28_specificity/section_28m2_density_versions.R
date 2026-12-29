# 28_specificity/section_28m2_density_versions.R
# Did excluding quiet windows that touched a tested H2AK119ub peak
# change the density comparison, and how many date splits supported it?
# Unit: one reference, quiet population, density decile and date split.
# Inputs: 28i split estimates, 28m displayed values for five releases.
# Outputs: tables/plots/density_support/ split membership, changes and
# denominators across figures. Both peak-start conventions are separate.
# Working directory: research/R
# Rscript 28_specificity/section_28m2_density_versions.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("23_peak_coordinates/full_peak_definition.R")
root <- peak_result_dir("28_specificity","tables")
out <- file.path(root,"plots/density_support")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
data <- fread(file.path(root,"local/density/density_strata.tsv"))
minimum <- 20L
versions <- c("initial","historical","fixed","mask_only","corrected")

# 28m2.1  Change only the exclusion in panels D and E ----
# Keep the same dates, reference and original widths. A split with
# fewer than twenty windows has no estimate. Losing a split can change
# both the mean and the population contributing to that mean.
original <- data[readable_bp_version=="original_nominal_bp" & set!="peaks"]
original[,kind:=sub("_(all|no_ub_peak)$","",set)]
original[,version:=ifelse(endsWith(set,"_all"),"first","restricted")]
split <- dcast(original,ref+kind+sel+decile~version,value.var=c("n","held_set_excess"))
split[,x:=decile+1L]
split[,available_first:=n_first>=minimum]
split[,available_restricted:=n_restricted>=minimum]
stopifnot(all(split$n_first>=split$n_restricted),
          all(split$available_first==is.finite(split$held_set_excess_first)),
          all(split$available_restricted==is.finite(split$held_set_excess_restricted)))
split[,removed:=n_first-n_restricted]
split[,delta:=held_set_excess_restricted-held_set_excess_first]
print(split[available_first!=available_restricted,.(ref,kind,x,sel,n_first,n_restricted)])
write_precise(split,file.path(out,"splits.tsv"))

# 28m2.2  Distinguish a different quiet population from loss of support ----
# The difference of the two plotted means need not equal the mean
# change on paired dates. Keep both, along with omitted strata.
mean_with_data <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
changes <- split[,.(splits_first=sum(available_first),splits_restricted=sum(available_restricted),
                    mean_first=mean_with_data(held_set_excess_first),
                    mean_restricted=mean_with_data(held_set_excess_restricted),
                    paired_change=mean_with_data(delta)),by=.(ref,kind,x)]
changes[,change:=mean_restricted-mean_first]
changes[,composition_change:=change-paired_change]
changes[,sign_change:=sign(mean_first)!=sign(mean_restricted)]
print(changes[splits_first>0L,.(deciles=.N,omitted=sum(splits_restricted==0L),
                                sign_changes=sum(sign_change,na.rm=TRUE),
                                largest_change=max(abs(change),na.rm=TRUE)),by=.(ref,kind)])
write_precise(changes,file.path(out,"effects.tsv"))

# 28m2.3  Record the actual denominator of every displayed range ----
# Six two-versus-two splits are possible. A visible point with a
# collapsed range can represent one supported split.
points <- rbindlist(lapply(versions,function(release) {
  d <- fread(file.path(root,"plots",release,"DE_density.tsv"))
  d[,version:=release]
  d
}))
points[,omitted:=6L-supported_splits]
points[,single:=supported_splits==1L]
support <- points[,.(points=.N,six_splits=sum(omitted==0L),fewer_than_six=sum(omitted>0L),
                     single=sum(single),minimum_splits=min(supported_splits)),by=version]
print(support)
write_precise(points,file.path(out,"displayed.tsv"))
write_precise(support,file.path(out,"support.tsv"))
cat("Saved five sets of display denominators in",out,"\n")
