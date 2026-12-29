# 56_flanks/section_56fl03_animal_models.R
# Do the measured strand differences track individual bases or the residual word score?
# Unit: a single animal on a given depth, age screen and gain or loss selection.
# Inputs: 56fl01 counts and 56g original, partitioned and nucleotide-adjusted designs.
# Outputs: 56_flanks/tables/flank_basis_{samples.tsv.gz,missing.tsv} and animal_fits.rds.
# Working directory: research/R
# Rscript 56_flanks/section_56fl03_animal_models.R

suppressPackageStartupMessages(library(dplyr))
source("56_flanks/flank_fits.R")
designs <- readRDS(file.path(direction_tables,"flank_models.rds"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. Follow a single WGBS mouse. In the points fit every dyad has
# unit weight. In the log2 fit the predicted discordance contributes
# fractional weight. A word without a discordance supplies zero.
first <- read_flanks("WGBS")
j <- with(first$support,which(sample=="1" & split=="11" & depth=="standard" & group=="gain"))
counts <- flank_deletions(first$histograms[[j]])
print(first$support[j,])
print(head(data.frame(word=read_preferences()$words,n=counts$n[1,],
      forward=counts$forward[1,],reverse=counts$reverse[1,])))
test <- estimate_flanks(first$histograms[[j]],designs,TRUE)
print(test["full",,])

# 2. Fit each animal separately. Retain the 19 chromosome omissions
# even for comparisons later combined into age or genotype effects.
# If a model lacks support, skip that whole study group and screen.
fit_study <- function(dataset) {
  data <- read_flanks(dataset)
  tags <- data$support[flank_tags]
  result <- lapply(seq_len(nrow(tags)),function(j) {
    check <- tags$group[j]=="gain" && tags$split[j]=="11" && tags$depth[j]=="standard"
    estimate_flanks(data$histograms[[j]],designs,check)
  })
  cat(dataset,length(result),"animals or repeated observations\n")
  list(tags=tags,estimates=result)
}
fits <- parallel::mclapply(flank_studies,fit_study,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(fits,is.list,TRUE))
if (length(bad)) stop(flank_studies[bad[1]]," ",fits[[bad[1]]])
tags <- bind_rows(lapply(fits,"[[","tags"))
estimates <- do.call(c,lapply(fits,"[[","estimates"))
by <- setdiff(flank_tags,"sample")
failed <- vapply(estimates,is.character,TRUE)
missing <- tags[failed,by]
missing$reason <- vapply(estimates[failed],identity,"")
missing <- distinct(missing,across(all_of(by)),.keep_all=TRUE)
keep <- !do.call(paste,tags[by]) %in% do.call(paste,missing[by])
print(missing)
stopifnot(!any(failed & keep))
estimates <- estimates[keep]
tags <- tags[keep,]
sample_fits <- t(vapply(estimates,function(x) as.numeric(t(x["full",,])),numeric(18)))
colnames(sample_fits) <- unlist(lapply(flank_methods,function(m) paste(m,flank_fields,sep="_")))
observed <- data.frame(tags,sample_fits)
write_precise(observed,file.path(flank_tables,"flank_basis_samples.tsv.gz"))
write_precise(missing,file.path(flank_tables,"flank_basis_missing.tsv"))
saveRDS(list(tags=tags,estimates=estimates),file.path(flank_tables,"animal_fits.rds"))
cat(nrow(observed),"mouse fits in",flank_tables,"\n")
