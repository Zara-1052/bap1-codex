# 29_specificity/section_29sp06_gene_body_controls.R
# Do the measured histone profiles follow expression and the direction of transcription?
# Unit    one of fourteen positions per gene and each adult laboratory library
# Inputs  29sp01 gene classifications and 29sp02 measured profiles
# Outputs 29_specificity/tables/ specificity_profiles, specificity_gene_checks and all-bin quiet sensitivity
# From research/R in mariner_env run
# Rscript 29_specificity/section_29sp06_gene_body_controls.R

library(data.table)
setDTthreads(1L)
source("29_specificity/reference_panels.R")
out <- specific_root
g <- readRDS(file.path(out,"regions.rds"))[region=="gene"]
checks <- fread(file.path(out,"all_bin_sensitivity.tsv.gz"))
marks <- c("k36me3","k36me2","me3","k4","ac","ring")
groups <- gene_groups(g)
groups$quiet_every_bin <- checks[all_quiet==TRUE,landmark]
np <- reticulate::import("numpy",convert=FALSE)
# Replicate the single-precision reduction in the original
# per-track table. Other computations retain double precision.
track_mean <- function(x) as.numeric(reticulate::py_to_r(np$mean(np$array(x,dtype="float32"))))

# 29sp06.1  Align all ten segments by gene ID, from 5′ to 3′ ----
# Averaging segments gives each tenth equal mass despite a
# possible one-base width difference. Use a compensated sum
# in the historical storage precision to preserve tied ranks.
tss <- g[part=="TSS"][order(landmark)]
link <- function(label) {
  z <- g[part==label]
  stopifnot(nrow(z)==nrow(tss),!anyDuplicated(z$landmark))
  i <- match(tss$landmark,z$landmark)
  z[i]
}
pieces <- lapply(paste0("body",1:10),link)
body_mean <- function(series) {
  total <- error <- numeric(nrow(tss))
  for (piece in pieces) {
    step <- float32(piece[[series]]-error)
    next_sum <- float32(total+step)
    error <- float32(float32(next_sum-total)-step)
    total <- next_sum
  }
  float32(total/length(pieces))
}
print(vapply(groups,length,1L))
print(tss[landmark %in% setdiff(groups$quiet,groups$quiet_every_bin), .(name,chrom,landmark,n_read_max)])
example <- profile_ids("k36me3","ctrl")[1L]
print(head(data.table(landmark=tss$landmark,TSS=tss[[example]],body=body_mean(example),
                      first=pieces[[1]][[example]],last=pieces[[10]][[example]])))

# 29sp06.2  Test expression concordance in each measured library ----
# Spearman correlation uses every gene with workbook expression
# available for that genotype. The terminal comparison uses the
# high-control-expression, all-gene-isolated subset.
measurements <- stats <- list()
for (marker in marks) for (condition in c("ctrl","mut")) {
  tracks <- profile_ids(marker,condition)
  high <- tss$landmark %in% groups$high_alone
  expression <- tss[[paste0("wb_",condition)]]
  measured <- is.finite(expression)
  for (track in tracks) {
    average <- body_mean(track)
    first <- pieces[[1]][[track]]
    last <- pieces[[10]][[track]]
    stats[[track]] <- data.table(mark=marker,gt=condition,track=track,n_expression=sum(measured),
      rho_expression=cor(expression[measured],average[measured],method="spearman"),n_high=sum(high),
      body=track_mean(average[high]),TSS=track_mean(tss[[track]][high]),last10=track_mean(last[high]),
      first10=track_mean(first[high]),last_greater=sum(last[high]>first[high]))
  }
  # Retain the original within-part order when summing each
  # profile. Keep the all-bin RNA restriction as its own variant.
  for (group_name in names(groups)) {
    selected <- g[landmark %in% groups[[group_name]]]
    for (part_name in unique(selected$part)) {
      region <- selected[part==part_name]
      stopifnot(nrow(region)==length(groups[[group_name]]))
      measurements[[length(measurements)+1L]] <- data.table(cohort=group_name,mark=marker,gt=condition,
           part=part_name,n=nrow(region),track=tracks,
           avg=vapply(tracks,function(k)track_mean(region[[k]]),0),
           median=vapply(tracks,function(k)float32(median(region[[k]])),0))
    }
  }
  cat(marker,condition,length(tracks),"tracks\n")
}
profiles <- rbindlist(measurements)
tests <- rbindlist(stats)
print(tests[,.(rho=mean(rho_expression),body=mean(body),last=mean(last10),first=mean(first10)),by=.(mark,gt)])
write_precise(tests,file.path(out,"specificity_gene_checks.tsv"))
write_precise(profiles[cohort!="quiet_every_bin"],file.path(out,"specificity_profiles.tsv"))
impact <- dcast(profiles[cohort %in% c("quiet","quiet_every_bin")],
           mark+gt+part+track~cohort,value.var=c("n","avg","median"))
impact[,shift:=avg_quiet_every_bin-avg_quiet]
print(impact[which.max(abs(shift))])
write_precise(impact,file.path(out,"gene_quiet_sensitivity.tsv"))
cat("Saved expression and positional checks in",out,"\n")
