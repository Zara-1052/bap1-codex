# 23_peak_coordinates/section_23co11_active_recount.R
# Does a second assignment of active chromatin show the same effect after extending the peaks?
# Unit    a library under a specified midpoint rule, adult H3K27me3 pair or collection date
# Inputs  the full 26j–q independent recount and original-coordinate calculation
# Outputs exact and rounded midpoint changes, all alternative pairings and compartment results
# From research/R in mariner_env run
# Rscript 23_peak_coordinates/section_23co11_active_recount.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "23_peak_coordinates/tables"
summary_dir <- file.path(out,"differences")
dir.create(summary_dir,showWarnings=FALSE,recursive=TRUE)
source("23_peak_coordinates/paired_measurements.R")
study <- "26_background"
original <- file.path(study,"tables")
revised <- file.path(out,study)

# 23co11.1  A fragment touching a boundary can enter two different tests ----
# The first rounds midpoint and interval to 50 bp bins. The second
# checks the individual midpoint base. Both require a readable bin.
# Use the latter on active bases outside the gap mask.
contrast <- function(name,keys,fields) {
  file <- file.path("compartment",paste0(name,".tsv"))
  x <- fread(file.path(original,file))
  y <- fread(file.path(revised,file))
  measurement_changes(x,y,keys,fields)
}
exact <- contrast("support/registrations",c("id","assay","route"),
              c("ex_tot","ex_up","ex_down","ex_invariant","ex_none"))
print(exact[change!=0,.(libraries=.N,count_change=sum(change)),by=.(assay,route,measure)])
write_precise(exact,file.path(summary_dir,"recount_exact_midpoints.tsv"))
paired <- contrast("active/a_library_shares","name",c("n_up","n_none","ex_up","ex_none"))
print(paired[change!=0])
write_precise(paired,file.path(summary_dir,"recount_adult_me3.tsv"))

# 23co11.2  Compare active bin and whole-peak definitions ----
# One adult comparison treats whole control H3K27ac peaks as units.
# A boundary crossing must change which peaks touch before this result
# can change. The other definitions directly count reassigned bins.
id <- c("definition","pairing","unit")
fields <- c("up","none","up_minus_none")
active <- contrast("active/a_me3_up_vs_none_effects",id,
                   c(fields,"territory_bins_up","territory_bins_none"))
gap_filter <- contrast("active/a_effects",id,fields)
effects <- rbindlist(list(all_readable=active,without_gap=gap_filter),idcol="eligibility")
print(effects[measure=="up_minus_none" & pairing=="numbered",
   .(as_read=mean(as_read),workbook=mean(workbook),max_change=max(abs(change)),
     positive=sum(workbook>0),changed_sign=sum(changed_sign)),by=.(definition,eligibility)])
write_precise(effects,file.path(summary_dir,"recount_active_effects.tsv"))
swaps <- contrast("active/f3_pairing",c("pairing","pair"),c("active_up","active_none","me3_only"))
print(swaps[measure=="active_none"])
write_precise(swaps,file.path(summary_dir,"recount_pairings.tsv"))

# 23co11.3  Return to compartment matching ----
# These comparisons use 25 kb PC1 groups and control-domain classes.
# Sum over call status, keeping age, route and spatial definition fixed.
# Compare all three assignment routes, including rejected specifications.
id <- c("qmode","dmode","split","assay","unit","weights","estimator","side")
results <- list()
for (route in c("full","read1","half")) {
  stem <- paste0("grid/",route,"_matched_contrasts_all_specs")
  results[[route]] <- contrast(stem,id,"value")
}
grid <- rbindlist(results,idcol="route")
print(grid[,.(tested=.N,changed=sum(change!=0,na.rm=TRUE),different_missing=sum(changed_missing),
             largest=max(abs(change),na.rm=TRUE)),by=route])
write_precise(grid,file.path(summary_dir,"recount_compartment.tsv.gz"))
cat("Saved active and domain effects in",summary_dir,"\n")
