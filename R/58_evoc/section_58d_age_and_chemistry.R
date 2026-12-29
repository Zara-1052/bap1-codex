# 58_evoc/section_58d_age_and_chemistry.R
# Which modification contributes to the developmental change in strand preference?
# Unit: one CpG measured on both strands of one pool under a specified coverage rule.
# Inputs: 58c strand arrays, 56a sampled sites, 53d scores, 45a libraries.
# Outputs: 58_evoc/tables/{assignments.tsv,measurements.tsv.gz,chemical_fits.rds}
# Working directory: research/R
# Rscript 58_evoc/section_58d_age_and_chemistry.R

suppressPackageStartupMessages(library(dplyr))
source("58_evoc/chemical_models.R")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
counts <- evoc_arrays()
panel <- evoc_panel()
pools <- evoc_pools()
jobs <- chemical_assignments(pools)
x <- strand_design(panel)
chrom <- match(panel$chrom,autosomes)
stopifnot(identical(dimnames(counts)[[4]],pools$sample_id))
values <- strand_values(counts)
each <- pmin(values$depth[,1, ],values$depth[,2, ])
all_pools <- Reduce(pmin,as.data.frame(each))

# 1. The adult effect is compared with the earlier one using different
# animals. P12 suffix and adult batch identify the independent controls
# that select the sites. They do not identify the four tested samples.
assignments <- bind_rows(lapply(jobs,function(job)
   data.frame(screen=job$screen,sex=job$sex,
     selection=paste(job$selected-1L,collapse=","),as.list(setNames(pools$sample_id[job$test],stage_names)))))
print(assignments)
write_precise(assignments,file.path(evoc_tables,"assignments.tsv"))

# 2. Inspect one P12 female control. Compare sites with coverage in this
# sample alone with those that also satisfy the other 15 pools. The
# signed difference subtracts the minus strand percentage from the plus.
one <- jobs[["11F"]]
gain <- screen_sites(panel,one$screen)$gain
j <- one$test[1]
held <- Reduce(pmin,as.data.frame(each[,one$test]))
use <- eligible_strands(gain,"each1",j,each,held,all_pools)
common <- eligible_strands(gain,"all1",j,each,held,all_pools)
cat(length(use),"measured,",length(common),"common\n")
print(head(panel[setdiff(use,common),1:5]))
print(counts[use[1], , ,j])
y <- strand_chemistry(values,use,j)
fit <- strand_fit(x[use, ],y,chrom[use],check=TRUE)
print(fit["full","A", ])
# M minus half the total tests whether methylation supplies half the
# signed change. A negative difference for a negative response means more.

# 3. Hold the strand model fixed. Repeat each selection under its
# original eligibility rules. Some smaller groups have only three rules.
fit_screen <- function(job) {
  groups <- screen_sites(panel,job$screen)
  held <- Reduce(pmin,as.data.frame(each[,job$test]))
  fits <- records <- list()
  for (group in evoc_groups) {
    rules <- if (group %in% c("gain","loss","stable")) evoc_rules else c("each1","all1","within3")
    for (rule in rules) {
      key <- paste(group,rule)
      models <- list()
      for (j in job$test) {
        take <- eligible_strands(groups[[group]],rule,j,each,held,all_pools)
        y <- strand_chemistry(values,take,j)
        b <- strand_fit(x[take, ],y,chrom[take],check=group=="gain" && rule=="each1")
        stopifnot(max(abs(b[, ,1]-b[, ,2]-b[, ,3]-b[, ,4]))<1e-8)
        models[[length(models)+1L]] <- b
        n <- values$depth[take, ,j]
        records[[paste(key,j)]] <- data.frame(group,screen=as.integer(job$screen),sex=job$sex,rule,
            sample=pools$sample_id[j],index=j-1L,available=length(take),eligible=sum(groups[[group]]),
            depth_min=min(n),depth_mean=mean(n),depth_median=median(n),
            field=colnames(y),t(b[1, , ]),row.names=NULL)
      }
      fits[[key]] <- age_contrasts(models)
    }
  }
  cat(job$screen,job$sex,length(fits),"comparisons\n")
  list(fits=fits,records=bind_rows(records))
}
results <- parallel::mclapply(jobs,fit_screen,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(results[[bad[1]]])
measurements <- bind_rows(lapply(results,"[[","records"))
models <- setNames(lapply(results,"[[","fits"),names(jobs))
print(measurements %>% filter(group=="gain",rule=="each1",field=="T",sex=="F") %>%
        select(screen,sample,eligible,available,A,TM))
print(models[["11F"]][["gain each1"]][,"full","A",evoc_forms])
write_precise(measurements,file.path(evoc_tables,"measurements.tsv.gz"))
saveRDS(models,file.path(evoc_tables,"chemical_fits.rds"))
cat(nrow(measurements),"fitted responses in",evoc_tables,"\n")
