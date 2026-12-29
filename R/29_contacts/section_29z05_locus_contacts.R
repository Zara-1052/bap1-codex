# 29_contacts/section_29z05_locus_contacts.R
# How strong are contacts between each Zic viewpoint and the same published partners?
# Unit    a contact between two groups of 5 kb bins, in one lab Hi-C library
# Inputs  29z03–04 endpoints and controls, 32b diagonals, 32h weights and 32i curves
# Outputs 29_contacts/tables/ library O/E and local controls, individual pixels and ICE profiles
# Working directory research/R
# Rscript 29_contacts/section_29z05_locus_contacts.R

library(data.table)
setDTthreads(1L)
source("29_contacts/zic_windows.R")
chromosome <- "chr9"
target_bins <- (90200000L%/%map_res):(92100000L%/%map_res-1L)
focal <- fread(file.path(p7_tables,"zic_focal.tsv"))
controls <- fread(file.path(p7_tables,"zic_controls.tsv.gz"))
regions <- readRDS(file.path(p7_tables,"zic_bins.rds"))
curves <- lab_expected()
names_pixel <- c("anchor","partner","flank","pixel","bin1","bin2")
repeated <- focal[rep(seq_len(nrow(focal)),each=length(shifts))]
stopifnot(identical(repeated[,..names_pixel],controls[,..names_pixel]),
          all(controls$offset==rep(shifts,nrow(focal))))

# 29z05.1  Follow a single adult control library from counts to preference ----
# A merged region can be wider than one bin. First calculate each
# observed / expected value, then average over unique eligible pixels.
example <- contact_samples[1]
raw <- lab_band("adult",example,chromosome)
mask <- lab_weights("adult","ice")[chrom==chromosome]
weights <- mask[[paste0(example,"_weight")]]
baseline <- distance_profile(curves,"adult",example,chromosome,"ice")
near_abc <- focal[anchor=="Zic_TSS" & partner=="P7_90698" & flank==1L]
abc_shifts <- controls[anchor=="Zic_TSS" & partner=="P7_90698" & flank==1L]
abc <- local_contacts(near_abc,abc_shifts,raw,weights,baseline$expected)
print(head(abc$cells[,.(left,right,count,expected,oe,same_mean,fixed_mean)]))
print(abc$scores)

# 29z05.2  Repeat the identical geometry for every map ----
# Raw, coverage-scaled and cis-balanced counts answer related
# sensitivity questions on the same shared bin support.
scores <- profiles <- pixels <- list()
for (stage in age_levels) {
  corrections <- setNames(lapply(map_schemes,function(s) lab_weights(stage,s)[chrom==chromosome]),map_schemes)
  for (sample_id in contact_samples) {
    band <- lab_band(stage,sample_id,chromosome)
    for (scheme in map_schemes) {
      w <- corrections[[scheme]][[paste0(sample_id,"_weight")]]
      curve <- distance_profile(curves,stage,sample_id,chromosome,scheme)
      z <- local_contacts(focal,controls,band,w,curve$expected)
      tag <- paste(stage,sample_id,scheme)
      scores[[tag]] <- cbind(age=stage,sample=sample_id,scheme=scheme,z$scores)
      pixels[[tag]] <- cbind(age=stage,sample=sample_id,scheme=scheme,
                             z$cells[,.(anchor,partner,flank,pixel,left,right,count,oe,same_mean,fixed_mean)])
      if (scheme=="ice") {
        for (view in c("Zic_TSS","summits")) {
          measured <- contact_track(regions$sets[[view]],target_bins,regions$valid,band,w,curve$expected)
          profiles[[paste(tag,view)]] <- cbind(age=stage,sample=sample_id,anchor=view,measured)
        }
      }
    }
    cat(stage,sample_id,"completed all three normalizations\n")
  }
}
library_values <- rbindlist(scores)
key <- c("age","sample","scheme","anchor","partner","flank")
stopifnot(!anyDuplicated(library_values,by=key))
print(library_values[analysis=="initial",.(pairs=.N,zero=sum(oe==0),incomplete=sum(nvalid<npix)),
                     by=.(age,scheme)])
write_precise(library_values[analysis=="initial",!"analysis"],file.path(p7_tables,"zic_contact_libraries.tsv.gz"))
write_precise(library_values[analysis=="single_TSS",!"analysis"],file.path(p7_tables,"zic_single_tss.tsv.gz"))
write_precise(rbindlist(profiles),file.path(p7_tables,"zic_contact_profiles.tsv.gz"))
saveRDS(rbindlist(pixels),file.path(p7_tables,"zic_pixel_values.rds"))
cat("Saved Zic library effects, single-promoter views and tracks in",p7_tables,"\n")
