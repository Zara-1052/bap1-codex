# 29_residue/section_29re01_k36_component.R
# Do the measured H3K36me3 declines persist under an illustrative H3K27me3 subtraction?
# Unit    one adult K36 track at each 4,001 bp summit and one of two H3K27me3 control halves
# Inputs  29sp05 empirical upper scenarios, 29k02 library map, 29l0 arrays and 29a plot identity checks
# Outputs 29_residue/tables/ subtracted_profiles.rds, sensitivity_checks.tsv and track_halves.tsv
# From research/R in mariner_env run
# Rscript 29_residue/section_29re01_k36_component.R

library(data.table)
setDTthreads(1L)
source("29_specificity/reference_panels.R")
source("29_residue/three_mark_inputs.R")
out <- residue_root
dir.create(out,recursive=TRUE,showWarnings=FALSE)
calibration <- as.data.table(tsv_decimal("29_specificity/tables/specificity_empirical.tsv"))[mark=="k36me3"]
active <- readRDS("29_specificity/tables/active_arms.rds")
library_key <- fread("29_k36/tables/k36_metadata.tsv")
identity <- fread(file.path(joint_root,"support/plot_best.tsv"))
signal <- readRDS(file.path(measured_root,"four_input.rds"))$signals
key <- fread(file.path(joint_root,"methyl/connected/methyl_keys_genes.tsv"))
proportion <- .30

# 29re01.1  Use the correct K36 animal numbers and H3K27me3 halves ----
# Both K36 antibodies use the same six pair labels. The first
# two H3K27me3 plot indices were exchanged against the sheet,
# so check their identity as a set before averaging them.
di <- library_key[mark=="H3K36me2"][order(condition,rep)]
tri <- library_key[mark=="H3K36me3"][order(condition,rep)]
shared <- c("tag","sex","birth_YYMMDD","condition","rep")
stopifnot(identical(di[,..shared],tri[,..shared]),nrow(tri)==12L)
groups <- list()
for (gt in c("ctrl","mut")) {
  plotted <- profile_ids("me3",gt)
  sheets <- identity[mark=="me3" & condition==gt][order(sheet_rep)]
  stopifnot(setequal(plotted[1:2],sheets$plot[1:2]),setequal(plotted[3:4],sheets$plot[3:4]),
            identical(tri[condition==gt,track],profile_ids("k36me3",gt)))
  groups[[gt]] <- data.table(condition=gt,plot=plotted,sheet=sheets$sheet_rep[match(plotted,sheets$plot)],
                             half=rep(c("A","B"),each=2L))
}
print(rbindlist(groups))
write_precise(rbindlist(groups),file.path(out,"track_halves.tsv"))

# 29re01.2  Scale the component by the matching genotype and K36 library ----
# Negative residuals remain negative after the signed log.
# This is a sensitivity parameter. It is not an estimate of
# the fraction of signal due to antibody cross-reactivity.
d <- active[match(signal$landmark,landmark)]
stopifnot(identical(d$chrom,signal$chrom),all(d$center==signal$center))
raw <- lab_pair(d,"k36me3")
reference <- lab_pair(d,"me3")
stopifnot(max(abs(historical_log(1+raw)-signal$k36me3))<1e-7)
panels <- list(main=seq_len(nrow(d)),genes=match(key$landmark,d$landmark))
stopifnot(!anyNA(panels$genes))
adjusted <- checks <- list()
for (number in 0:1) {
  half_name <- c("A","B")[number+1L]
  tracks <- calibration[half==number][match(tri$track,track)]
  stopifnot(identical(tracks$gt,tri$condition))
  upper <- matrix(tracks$upper,2L,6L,byrow=TRUE)
  j <- 2L*number+1:2
  proxy <- (reference[,,j[1L]]+reference[,,j[2L]])/2
  residual <- raw
  for (i in 1:6) for (g in 1:2)
     residual[,g,i] <- raw[,g,i]-proportion*upper[g,i]*proxy[,g]
  signed <- sign(residual)*historical_log(1+abs(residual))
  adjusted[[paste0("subtract_",half_name)]] <- signed
  for (population in names(panels)) {
    use <- panels[[population]]
    negative <- residual[use,,,drop=FALSE]<0
    delta <- mark_changes(signed,1:6)
    original <- mark_changes(signal$k36me3,1:6)
    checks[[length(checks)+1L]] <- data.table(population,half=half_name,n=length(use),
       negative=sum(negative),fraction_negative=mean(negative),
       rho=cor(original[use],delta[use],method="spearman"))
  }
}
summary <- rbindlist(checks)
print(summary)
write_precise(summary,file.path(out,"sensitivity_checks.tsv"))
saveRDS(list(landmark=d$landmark,adjusted=adjusted),file.path(out,"subtracted_profiles.rds"))
cat("Saved paired subtraction scenarios for",nrow(d),"sites in",out,"\n")
