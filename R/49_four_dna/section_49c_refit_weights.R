# 49_four_dna/section_49c_refit_weights.R
# Can the four histone groups be balanced at the same DNA levels?
# Unit: one summit in a histone assignment and DNA training half.
# Inputs: 49b designs and populations, 29l2 entropy solver.
# Outputs: 49_four_dna/tables/fits/ for each population and model, fit_summary.tsv.
# Working directory: research/R
# Rscript 49_four_dna/section_49c_refit_weights.R

suppressPackageStartupMessages(library(data.table))
source("49_four_dna/refit_groups.R")
source("shared/precision.R")
tables <- Sys.getenv("BAP1_MATCHED_DIR","49_four_dna/tables")
out <- file.path(tables,"fits")
dir.create(out,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
setDTthreads(1L)
studies <- c("genes","main","remote","sides","body","solo","nearby")
jobs <- rbindlist(lapply(studies,function(name)
  data.table(analysis=name,model=models_by_question[[name]])))
read_cohort <- function(name) readRDS(file.path(tables,"cohorts",paste0(name,".rds")))
read_design <- function(name) readRDS(file.path(tables,paste0(population(name),"_design.rds")))

# 1. Examine one gene in one assignment. The me1 and K36 labels
# use separate libraries from the measurements that check the ranking.
genes <- read_cohort("genes")
design <- read_design("genes")
signals <- Sys.getenv("BAP1_FOUR_SIGNALS","../investigations/polycomb/results/rebalance")
library_key <- fread(file.path(signals,"libraries.tsv"))
s8 <- library_key[assay=="k" & grepl("_S8_",file,fixed=TRUE)]
stopifnot(nrow(s8)==1L,s8$condition=="mut",s8$rep==4L,s8$sample_index==3L)
print(s8[,.(key,rep,sample_index,animal_tag)])
assignment <- classify_marks(design,1L)
print(assignment$sites[1:4,.(landmark,group,selected_m,selected_k,checked_m,checked_k)])
print(head(as.data.frame(training_DNA(genes$dna,1L,"dna"))))
print(genes$sites[1,c("gene","landmark","n_window")])

# 2. The five main populations differ by required measurements. Keep
# neighboring and isolated summit fits separate. In each family use a
# whole-assignment exclusion if the fitted support is too concentrated.
fit_comparison <- function(name,model) {
  cat("Fitting",name,model,"\n")
  design <- read_design(name)
  cohort <- read_cohort(name)
  result <- fit_panel(design,cohort,model,if (population(name)=="genes") 20 else 40)
  uses_s8 <- vapply(seq_len(nrow(design$plan)),function(i) {
    plan <- design$plan[i]
    s8$rep %in% c(pair_ids(plan$choose_k),pair_ids(plan$verify_k))
  },TRUE)
  stopifnot(all(result$restricted==!uses_s8))
  prefix <- file.path(out,paste0(name,"_",model,"_"))
  write_precise(result$fits,paste0(prefix,"fits.tsv.gz"))
  write_precise(result$checks,paste0(prefix,"checks.tsv.gz"))
  saveRDS(result$weights,paste0(prefix,"weights.rds"))
  saveRDS(result[c("groups","accepted","restricted","common")],paste0(prefix,"support.rds"))
  cat(name,model,sum(result$accepted),"supported assignments\n")
  data.frame(analysis=name,model,sites=nrow(cohort$sites),fits=nrow(result$fits),
     supported=sum(result$accepted),without_S8=sum(result$accepted & result$restricted),
     smallest_ess=min(result$fits$minimum_ess,na.rm=TRUE),max_error=max(result$fits$max_smd,na.rm=TRUE))
}
fits <- parallel::mclapply(seq_len(nrow(jobs)),function(i)
     fit_comparison(jobs$analysis[i],jobs$model[i]),mc.cores=workers,mc.preschedule=FALSE)
failed <- which(!vapply(fits,is.data.frame,TRUE))
if (length(failed)) {print(jobs[failed]);stop(fits[[failed[1]]])}
summary <- rbindlist(fits)
print(summary)
write_precise(summary,file.path(tables,"fit_summary.tsv"))
cat("Per-arm estimates, controls, weights and rotation masks in",out,"\n")
