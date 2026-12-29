# 65_histones/01_runs/section_65b6_match_releases.R
# Which laboratory releases do the eight surviving P12 H2AK119ub libraries reproduce?
# Unit    One peak keyed by chromosome, start and end, including all unmatched positions.
# Inputs  65b5 independent reports and the original 65c laboratory tables.
# Outputs 65_histones/01_runs/early_ub/{release_matches,release_residuals}.tsv and
#         per-position joined tables under early_ub/releases/.
# From research/R in mariner_env run   Rscript 65_histones/01_runs/section_65b6_match_releases.R

source("shared/precision.R")
source("65_histones/01_runs/report_reader.R")
root <- "65_histones/01_runs"
folder <- file.path(root,"early_ub")
out <- file.path(folder,"releases")
dir.create(out,showWarnings=FALSE)
reports <- readRDS(file.path(root,"tables/reports.rds"))
data.table::setDTthreads(1L)
targets <- c(p12_ub_250823="full",p12_ub_261008_originaldb="summit",p12_ub_08052025="summit")
values <- c("Conc","A","B","Fold","p","FDR")

# 1. The August 2025 comparison is historical. The sheet for
# that run names other files, so matching effects at its shared
# positions do not establish that its original BAMs are the same.
matched <- residuals <- list()
for (name in names(targets)) {
  stage <- targets[[name]]
  current <- read_report(file.path(folder,"direct",stage,"report.tsv.gz"))$data
  previous <- reports[[name]]$data
  stopifnot(!anyDuplicated(current$coordinate),!anyDuplicated(previous$coordinate))
  key <- union(current$coordinate,previous$coordinate)
  a <- match(key,current$coordinate)
  b <- match(key,previous$coordinate)
  joined <- data.frame(position=key,recount=current$row[a],laboratory=previous$row[b],
       new_call=current$significant[a],old_call=previous$significant[b],
       new_direction=sign(current$Fold[a]),old_direction=sign(previous$Fold[b]))
  both <- !is.na(a) & !is.na(b)
  print(table(recount=!is.na(a),laboratory=!is.na(b)))

  # 2. Assess every shared value even if it failed FDR control.
  # Compare the concentration and effect separately, since the
  # reported Fold incorporates shrinkage and group means do not.
  for (field in values) {
    delta <- current[[field]][a]-previous[[field]][b]
    joined[[paste0("difference_",field)]] <- delta
    worst <- which.max(abs(delta))
    residuals[[paste(name,field)]] <- data.frame(release=name,field,
       maximum=max(abs(delta[both])),largest=key[worst],
       current=current[[field]][a[worst]],previous=previous[[field]][b[worst]],
       median_abs=median(abs(delta[both])),n_abs_1e9=sum(abs(delta[both])>1e-9))
  }
  matches <- joined[both,]
  matched[[name]] <- data.frame(release=name,stage,new_n=nrow(current),lab_n=nrow(previous),
     shared=sum(both),new_calls=sum(current$significant),lab_calls=sum(previous$significant),
     new_up=sum(current$up),lab_up=sum(previous$up),joint=sum(matches$new_call & matches$old_call),
     new_only=sum(matches$new_call & !matches$old_call),lab_only=sum(matches$old_call & !matches$new_call),
     signs_equal=mean(matches$new_direction==matches$old_direction),
     unshared_calls=sum(current$significant[!current$coordinate %in% previous$coordinate])+
                      sum(previous$significant[!previous$coordinate %in% current$coordinate]))
  write_precise(joined,file.path(out,paste0(name,".tsv.gz")))
}
counts <- do.call(rbind,matched)
differences <- do.call(rbind,residuals)
print(counts)
print(subset(differences,field=="Fold"))
write_precise(counts,file.path(folder,"release_matches.tsv"))
write_precise(differences,file.path(folder,"release_residuals.tsv"))
cat("Saved matched effects and all single-version rows in",out,"\n")
