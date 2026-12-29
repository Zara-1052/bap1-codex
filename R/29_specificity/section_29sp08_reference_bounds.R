# 29_specificity/section_29sp08_reference_bounds.R
# Could the apparent rise in H3K36me3 be accounted for by a component proportional to H3K27me3?
# Unit    one half-split, reference definition, threshold, calibration choice and test group
# Inputs  29sp02 profiles and 29sp05 exact active-site labels
# Outputs 29_specificity/tables/ specificity_reference, pairs, admixture and selected reference memberships
# From research/R in mariner_env run
# Rscript 29_specificity/section_29sp08_reference_bounds.R

library(data.table)
setDTthreads(1L)
source("29_specificity/quiet_profiles.R")
out <- specific_root
regions <- readRDS(file.path(out,"regions.rds"))
active <- readRDS(file.path(out,"active_arms.rds"))
genes <- regions[region=="gene"]
reference <- regions[region=="reference"]
group <- gene_groups(genes)
levels <- c(0,.5,.8,.9)

# 29sp08.1  Calibrate outside the active measurements ----
# The transcribed positive controls include the ten segments
# of each isolated high-expression gene. Remove any candidate
# negative reference touching a tested 4,001 bp interval.
body <- genes[landmark %in% group$high_alone & startsWith(part,"body")]
removed <- touching(reference,centered_region(active,2000L))>0L
quiet <- reference[!removed]
masks <- quiet_groups(quiet)
print(vapply(masks,sum,0))
print(reference[removed,.(landmark,chrom,start,end)][1:3])
denominator <- list(genes=list(ctrl=colMeans(lab_values(body,"k36me3","ctrl")),
                             mut=colMeans(lab_values(body,"k36me3","mut"))),
                    native=list(ctrl=rep(1,6),mut=rep(1,6)))
both <- active$tag=="both"
groups <- list(both=both,both_no_chr9=both & active$chrom!="chr9",
   other_new=active$tag=="new_only",other_ring=active$tag=="ring_only",rest=active$tag=="other",
   all_new=active$relative_new,high_absolute=active$ref_mut>=1)
stopifnot(sum(both)==17L)

# 29sp08.2  Apply two hypothetical component bounds ----
# In the severe scenario the test's entire H3K27me3 level in
# mutants can contribute and controls receive no subtraction.
# The constant scenario applies the same coefficient to the
# between-condition difference. Neither is a calibration of
# biochemical specificity.
contrast <- function(x,check,ref_h,ref_x,norm) {
  mut <- colMeans(lab_values(x,"k36me3","mut"))/norm$mut
  ctrl <- colMeans(lab_values(x,"k36me3","ctrl"))/norm$ctrl
  hm <- mean(lab_values(x,"me3","mut")[,check])
  hc <- mean(lab_values(x,"me3","ctrl")[,check])
  severe <- ref_x/norm$mut*(hm/ref_h)
  fixed <- (hm-hc)/ref_h*ref_x/norm$mut
  observed <- mut-ctrl
  remaining <- observed-severe
  margin <- qt(.975,5)*sd(remaining)/sqrt(6)
  list(summary=data.table(n=nrow(x),xm=mean(mut),xc=mean(ctrl),hm,hc,observed=mean(observed),
        worst=mean(severe),constant=mean(fixed),remaining=mean(remaining),
        low=mean(remaining)-margin,high=mean(remaining)+margin,positive_pairs=sum(remaining>0)),
       details=data.table(pair=1:6,xm=mut,xc=ctrl,worst=severe,observed,remaining))
}

# 29sp08.3  Measure the reference scale in the opposite me3 libraries ----
# Select on one mutant half, then use its complement here and
# in the test group. The same K36 libraries span both operations.
controls <- panels <- pairs <- labels <- list()
for (group_name in names(masks)) {
  z <- quiet[which(masks[[group_name]])]
  h_ctrl <- lab_values(z,"me3","ctrl")
  h_mut <- lab_values(z,"me3","mut")
  for (half in c(0L,2L)) {
    index <- half_indices(half)
    score <- rowMeans(h_mut[,index$select])
    for (p in levels) {
      boundary <- as.numeric(quantile(score,p))
      use <- which(score>=boundary)
      retained <- z[use]
      h0 <- mean(h_ctrl[use,index$test])
      h1 <- mean(h_mut[use,index$test])
      x1 <- colMeans(lab_values(retained,"k36me3","mut"))
      x0 <- colMeans(lab_values(retained,"k36me3","ctrl"))
      stopifnot(length(use)>=20L,min(h0,h1,x0,x1)>0)
      key <- data.table(reference=group_name,select=half,quantile=p)
      labels[[length(labels)+1L]] <- cbind(key,landmark=retained$landmark,selected=score[use],cutoff=boundary)
      controls[[length(controls)+1L]] <- cbind(key,n=length(use),hc=h0,hm=h1,xc=mean(x0),xm=mean(x1),
                                                  max_alpha=mean(x1)/h1)
      for (scale in names(denominator)) for (population in names(groups)) {
        y <- contrast(active[which(groups[[population]])],index$test,h1,x1,denominator[[scale]])
        panels[[length(panels)+1L]] <- cbind(key,scale=scale,group=population,n_ref=length(use),y$summary)
        if (group_name=="quiet_zero" && p==.8 && population=="both" && scale=="genes")
           pairs[[length(pairs)+1L]] <- cbind(select=half,y$details)
      }
    }
  }
}
results <- rbindlist(panels)
print(results[reference=="quiet_zero" & quantile==.8 & scale=="genes" & group=="both",
        .(select,n,n_ref,observed,worst,remaining,low,high)])
write_precise(rbindlist(controls),file.path(out,"specificity_reference.tsv"))
write_precise(rbindlist(pairs),file.path(out,"specificity_pairs.tsv"))
write_precise(results,file.path(out,"specificity_admixture.tsv.gz"))
write_precise(rbindlist(labels),file.path(out,"admixture_references.tsv.gz"))
cat("Saved",nrow(results),"additive-component sensitivities in",out,"\n")
