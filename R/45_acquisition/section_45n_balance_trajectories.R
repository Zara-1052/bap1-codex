# 45_acquisition/section_45n_balance_trajectories.R
# Do normally gaining and losing windows differ after balancing endpoints?
# Unit: primary 500 bp tile in a control-only discovery stratum.
# Inputs: 45a tile measurements, 45b role definitions.
# Outputs: 45_acquisition/tables/balance_age{,_support}.tsv and balance_age_splits.tsv.gz
# Working directory: research/R
# Rscript 45_acquisition/section_45n_balance_trajectories.R

suppressPackageStartupMessages(library(dplyr))
source("45_acquisition/matching_age.R")
source("shared/precision.R")
tables <- "45_acquisition/tables"
pools <- read.delim(file.path(tables,"libraries.tsv"))
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
definitions <- list(unweighted=character(),span="abs_screen",midpoint=c("abs_screen","midpoint"),
    reversed=c("abs_screen","midpoint","CG"),early=c("abs_screen","screen_early"),
    adult=c("abs_screen","screen_adult"),adult_state=c("abs_screen","screen_adult","screen_hmc"),
    adult_cg=c("abs_screen","screen_adult","screen_hmc","CG"),
    adult_sequence=c("abs_screen","screen_adult","screen_hmc","CG","GC","mask"),
    adult_fine=c("span_fine","adult_fine","hmc_fine"),
    three_arms=c("screen_adult","screen_hmc","CG"),three_fine=c("adult_fine","hmc_fine","CG"))
tiles <- bind_rows(lapply(autosomes,primary_500))
cat(nrow(tiles),"primary windows\n")

# 1. Keep the screening measurements distinct from the held-out outcomes.
# Combine 5-point bins, 2.5-point fine bins and categorical measures of
# sequence context. Each digit represents a different matching variable.
matching_bins <- function(z,fields) {
  fine <- c(span_fine="abs_screen",adult_fine="screen_adult",hmc_fine="screen_hmc")
  code <- numeric(nrow(z))
  for (name in fields) {
    level <- if (name %in% c("CG","GC","mask")) z[[name]] else if (name %in% names(fine))
      floor(z[[fine[[name]]]]/2.5) else floor(z[[name]]/5)
    stopifnot(min(level)>=0,max(level)<64)
    code <- 64*code + level
  }
  match(code,sort(unique(code)))
}
change <- discovery_shift(tiles,1,1,pools)
study <- tiles[abs(change)>=20, ]
profile <- age_variables(study,1,1,pools)
bin <- matching_bins(profile,definitions$adult_state)
arm <- ifelse(profile$screen>0,1L,2L)
example <- overlap_mass(arm,bin,match(study$chrom,autosomes))
common <- which(example$mass>0)[1]
print(head(data.frame(profile[bin==common,c("screen","screen_adult","screen_hmc","total_adult_ctrl")],
                      weight=example$weight[bin==common])))

# 2. Balancing adult state and span is a different question from
# balancing the midpoint or also including stable sites. Keep all variants.
evaluate <- function(fold) {
  early <- age_folds$early[fold]
  late <- age_folds$late[fold]
  delta <- discovery_shift(tiles,early,late,pools)
  label <- case_when(delta>=20~1L,delta<= -20~2L,abs(delta)<=5~3L,TRUE~4L)
  rows <- metrics <- list()
  for (k in 2:3) {
    take <- which(label<=k)
    x <- tiles[take, ]
    z <- age_variables(x,early,late,pools)
    stopifnot(all(z$screen==delta[take]))
    chromosome <- match(x$chrom,autosomes)
    for (model in names(definitions)) {
      if (startsWith(model,"three")!=(k==3L)) next
      key <- matching_bins(z,definitions[[model]])
      fit <- weighted_arms(z[balance_fields],label[take],key,chromosome)
      metrics[[model]] <- data.frame(early,late,model,fit$support)
      cat(early,late,model,fit$support$mass[1],"matched mass per arm\n")
      for (i in seq_len(k)) for (j in 0:(i-1L)) {
        value <- fit$means[[i]]
        if (j>0L) value <- value-fit$means[[j]]
        rows[[length(rows)+1L]] <- data.frame(model,arm=arm_names[i],
             reference=if (j==0L) "" else arm_names[j],early,late,omitted=rownames(value),value,row.names=NULL)
      }
    }
  }
  list(splits=bind_rows(rows),support=bind_rows(metrics))
}
parts <- parallel::mclapply(1:4,evaluate,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(parts[[bad[1]]])
splits <- bind_rows(lapply(parts,"[[","splits"))
support <- bind_rows(lapply(parts,"[[","support"))
write_precise(splits,file.path(tables,"balance_age_splits.tsv.gz"))
write_precise(support,file.path(tables,"balance_age_support.tsv"))

# 3. The range over splits describes which pools trained the model.
# The interval varies the chromosome contribution at fixed pool identities.
groups <- split(splits,paste(splits$model,splits$arm,splits$reference))
effects <- bind_rows(lapply(groups,function(x) {
  values <- split(x[balance_fields],paste(x$early,x$late))
  data.frame(x[1,c("model","arm","reference")],fold_interval(lapply(values,as.matrix)),row.names=NULL)
}))
print(filter(effects,reference=="gain",arm=="loss",measure=="total_adult"))
write_precise(effects,file.path(tables,"balance_age.tsv"))
cat("Saved matched trajectory estimates and support in",tables,"\n")
