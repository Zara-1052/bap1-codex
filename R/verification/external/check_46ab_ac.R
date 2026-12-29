# Rscript verification/external/check_46ab_ac.R
# Original ten digit output. Use 2e-10 absolute for fits and means.
# The LP tolerance is 1e-7 in unit mass, as in the source simplex check.
# Require exact feasibility, memberships, denominators and directions.
source("shared/formats.R")
source("shared/precision.R")
source("verification/core/compare.R")
data.table::setDTthreads(1L)
root <- "46_ring_dna"
ref <- "../investigations/ring_dna/results"
table <- file.path(root,"tables")
historical <- file.path(root,"historical")
ev <- list()
base <- c("panel","active","window","support")
keys <- list(contribution=c("panel","group","mark","direction","rule"),
             full_comparison=c("panel","group","mark","which"),mature_effects=c(base,"group"),
             mature_mixture_bounds=c(base,"test","rule"))
for (tag in names(keys)) {
  file <- paste0(tag,if (tag=="mature_effects") ".tsv.gz" else ".tsv")
  directory <- if (startsWith(tag,"mature")) table else historical
  x <- read_tsv(file.path(directory,file))
  y <- read_tsv(file.path(ref,file))
  id <- keys[[tag]]
  exact <- c(id,"n","events","ref_n","ref_events","feasible",paste0("n",1:4))
  decimal <- setdiff(names(y),exact)
  for (field in intersect(decimal,c("mean","median","rate_difference","delta","lo","hi"))) {
    x[[paste0(field,"_sign")]] <- sign(x[[field]])
    y[[paste0(field,"_sign")]] <- sign(y[[field]])
  }
  stopifnot(!anyDuplicated(x[id]),!anyDuplicated(y[id]))
  ev[[tag]] <- compare_tables(x,y,tag,id,decimal,atol=if (tag=="mature_mixture_bounds") 1e-7 else 2e-10,rtol=5.1e-10)
}
actual <- readRDS(file.path(table,"mature_cores.rds"))
previous <- read_parquet(file.path(ref,"mature_cores.parquet"))
ev$cores <- compare_tables(actual,previous,"mature_cores",numeric_fields=names(previous)[-(1:8)],atol=1e-12)
# Trace 09a's corrected calls into the full-peak subset. Compare to the
# old membership on identical source rows, not against another sample.
joined <- readRDS(file.path(table,"contribution_sites.rds"))
changes <- do.call(rbind,lapply(c("mc","hmc","total"),function(mark) {
  old <- joined[[paste0("archive_",mark,"_call")]]
  new <- joined[[paste0("corrected_",mark,"_call")]]
  selected <- which(old!=new)
  if (!length(selected)) return(NULL)
  data.frame(mark,joined[selected,c("chrom","center","source_idx","ring_direction","ctrl_ac")],
     old=old[selected],new=new[selected])
}))
write_precise(changes,"verification/external/46ab_call_changes.tsv")
print(changes)
endpoints <- read_tsv(file.path(table,"endpoint_changes.tsv"))
print(aggregate(cbind(events_old,events_new,ref_events_old,ref_events_new)~panel,endpoints,sum))
stopifnot(all(endpoints$n_old==endpoints$n_new),
          all(endpoints$events_new[endpoints$panel=="core"]==endpoints$events_old[endpoints$panel=="core"]))
save_comparison(do.call(rbind,ev),"verification/external/46ab_ac.tsv")
