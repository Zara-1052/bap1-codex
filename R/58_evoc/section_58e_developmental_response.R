# 58_evoc/section_58e_developmental_response.R
# Did the mutant strand response mature differently, and which modification changed?
# Unit: eight assignments of control pools, with four measured pairs per age.
# Inputs: per-assignment models and chromosome refits from 58d.
# Outputs: 58_evoc/tables/{fit_index.tsv,chromosome_fits.rds,estimates.tsv.gz}
# Working directory: research/R
# Rscript 58_evoc/section_58e_developmental_response.R

suppressPackageStartupMessages(library(dplyr))
source("58_evoc/chemical_models.R")
models <- readRDS(file.path(evoc_tables,"chemical_fits.rds"))
jobs <- chemical_assignments()
compare <- list(c("gain","loss"),c("gain","stable"),c("gain_KR","gain_Aclow"))
stopifnot(identical(names(models),names(jobs)))

# 1. Begin with gains in one assignment. The interaction is the adult
# mutant effect minus the P12 effect. Subtract inside the assignment,
# including for every chromosome omission.
example <- models[["11F"]][["gain each1"]]
print(example[,"full","A",c(evoc_forms,"M_minus_halfT")])
stopifnot(max(abs(example["interaction", , , ]-example["adult", , , ]+example["P12", , , ]))<1e-9)

# 2. Where both populations support a coverage rule, compare their
# effects under the very same DNA pool and chromosome assignments.
for (pair in compare) for (rule in evoc_rules) {
  keys <- paste(pair,rule)
  if (!all(keys %in% names(models[[1]]))) next
  label <- paste(paste(pair,collapse="_minus_"),rule)
  for (i in seq_along(models))
    models[[i]][[label]] <- models[[i]][[keys[1]]]-models[[i]][[keys[2]]]
}
names_models <- names(models[[1]])
stopifnot(all(vapply(models,function(x) identical(names(x),names_models),TRUE)))
index <- data.frame(group=sub(" .*","",names_models),rule=sub(".* ","",names_models),
                    index=seq_along(names_models)-1L)
axes <- list(model=names_models,assignment=names(jobs),contrast=development_terms,
             omitted=c("full",autosomes),term=strand_outputs,field=chemical_terms)
fits <- array(NA_real_,lengths(axes),dimnames=axes)
for (i in names(jobs)) for (model in names_models) fits[model,i, , , , ] <- models[[i]][[model]]
write_precise(index,file.path(evoc_tables,"fit_index.tsv"))
saveRDS(fits,file.path(evoc_tables,"chromosome_fits.rds"))

# 3. Two screens share each measured pool. For a single-age response,
# average over only the alternative choices at the other age. For an
# interaction or an age contrast there is no corresponding single pair.
pool_ids <- function(age) {
  vapply(jobs,function(job) {
    selection <- if (age=="P12") job$early else job$adult
    paste0(job$sex,3L-selection)
  },"")
}
print(rbind(P12=pool_ids("P12"),adult=pool_ids("adult")))
intervals <- function(model,contrast) {
  z <- fits[model, ,contrast, , , ]
  # In each row of the output, field varies before the next coefficient.
  measurements <- aperm(z,c(1,2,4,3))
  dim(measurements) <- c(8L,20L,length(chemical_terms)*length(strand_outputs))
  point <- measurements[,1, ]
  avg <- apply(measurements,c(2,3),mean)
  value <- avg[1, ]
  half <- qt(.975,18)*sqrt(18/19*colSums(sweep(avg[-1, ],2,colMeans(avg[-1, ]))^2))
  label <- strsplit(model," ",fixed=TRUE)[[1]]
  result <- data.frame(group=label[1],rule=label[2],contrast,
      term=rep(strand_outputs,each=length(chemical_terms)),field=rep(chemical_terms,times=length(strand_outputs)),
      value,lo=value-half,hi=value+half,screen_min=apply(point,2,min),screen_max=apply(point,2,max),
      negatives=colSums(point<0))
  if (grepl("^(P12|adult)",contrast)) {
    ids <- pool_ids(sub("_.*","",contrast))
    stopifnot(all(table(ids)==2L))
    by_pair <- rowsum(point,ids)[pair_labels, ]/2
    stopifnot(max(abs(colMeans(by_pair)-value))<1e-9)
    error <- qt(.975,3)*apply(by_pair,2,sd)/2
    for (pair in pair_labels) result[[pair]] <- by_pair[pair, ]
    result$pool_lo <- value-error
    result$pool_hi <- value+error
  }
  result
}
records <- lapply(names_models,function(model)
  bind_rows(lapply(development_terms,function(effect) intervals(model,effect))))
estimates <- bind_rows(records)

# 4. Compare the main model with a common-CpG restriction. Loss of
# sites can change the target population, even when all groups have
# enough coverage to fit the same set of predictors.
print(estimates %>% filter(group=="gain",rule %in% c("each1","all1","all3"),term=="A",
                  contrast %in% c("P12","adult","interaction"),field %in% c("T","M","H","M_minus_halfT")) %>%
        select(rule,contrast,field,value,lo,hi,negatives,pool_lo,pool_hi))
write_precise(estimates,file.path(evoc_tables,"estimates.tsv.gz"))
cat(nrow(estimates),"contrasts and",length(fits),"coefficient and mean entries in",evoc_tables,"\n")
