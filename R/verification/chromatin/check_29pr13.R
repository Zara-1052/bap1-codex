# Rscript verification/chromatin/check_29pr13.R
# Test the recorded one-line probes with saved results and sample
# identities. Historical worker choices describe that run only.
source("verification/chromatin/compare_tables.R")
source("shared/precision.R")
folder <- "verification/chromatin"
source_dir <- "../investigations/polycomb/logs"
prior <- function(name) readLines(file.path(source_dir,paste0(name,".log")),warn=FALSE)
records <- function(name) fread(file.path(folder,paste0(name,".tsv")))

# 1. Check the exact EV roster and states in the two readiness commands.
# The original permits and scheduler state are historical observations.
capacity <- prior("esc_capacity_ready")
ready <- prior("ev_module_ready")
py_hashes <- function(z) sum(grepl("^[a-f0-9]{64} .*/investigations/polycomb/code/[^/ ]+[.]py$",z))
for (z in list(capacity,ready)) {
  stopifnot(any(grepl("exit 0 at ",z,fixed=TRUE)))
  print(grep("Python programs|Proof and worker",z,value=TRUE))
  cat("Direct Python source digests recorded",py_hashes(z),"\n")
}
allocation <- records("27_worker_choices")
selected <- allocation[ordinary==2 & ready==TRUE & stage %in% c("none","trim")]
stopifnot(selected[stage=="none",mapper]==3L,selected[stage=="trim",mapper]==2L)
plan <- records("27_collection_limits")
sample <- plan[step<14 & limit==14][order(step)]
stopifnot(identical(sample$cell,rep(c("vec_wt","vec_ko"),each=7L)),
          plan[step==12 & limit==13,operation]=="current_only",
          plan[step==13 & limit==14,operation]=="current_only",
          plan[step==14 & limit==14,operation]=="deferred")
id <- sample$run_accession[sample$step==10L]
stopifnot(grepl(id,capacity[3],fixed=TRUE))
print(sample[,.(step,run_accession,cell,operation)])
write_precise(selected,file.path(folder,"29pr13_workers.tsv"))
write_precise(plan[limit %in% c(13,14) & step<=14],file.path(folder,"29pr13_boundaries.tsv"))

# 2. Before being made a program the P21 crossover was an inline
# calculation. Confirm every count, all four effective sizes and
# the numerical check of adjusted log ratios in that earlier log.
logged <- prior("k36_profile_counts")
roots <- "29_k36_context/tables"
sizes <- fread(file.path(roots,"p21_support.tsv"))
cross <- fread(file.path(roots,"p21_cells.tsv"))
roles <- readRDS(file.path(roots,"active_reference.rds"))
level <- fread(file.path(roots,"k36_overlap_context.tsv"))
stopifnot(identical(level$landmark,roles$landmark))
h <- c("P21_H3K27me3","P21_H3K36me2")
get_values <- function(field) as.matrix(roles[,paste0(h,"_",field),with=FALSE])
error <- abs(get_values("adj")-log2((get_values("IP")+.25)/(get_values("input")+.25)))
prior_error <- as.numeric(sub("formula max error ","",grep("^formula max error",logged,value=TRUE)))
# Numpy and R log2 can differ by one double-precision unit.
stopifnot(length(prior_error)==1L,prior_error<1e-10,max(error)<1e-10)
cat("Formula maximum in original",prior_error,"R",max(error),"\n")
lookup <- function(k) {
  found <- grep(paste0("^",k," +"),logged,value=TRUE)
  stopifnot(length(found)==1L)
  as.numeric(sub("^.* +","",found))
}
expected <- vapply(sizes$group,lookup,numeric(1))
stopifnot(all(round(sizes$effective,6)==expected))
counts <- matrix(0,2,2)
for (flag in c(FALSE,TRUE)) {
  line <- grep(paste0("^",if(flag)"True" else "False"," +"),logged,value=TRUE)
  stopifnot(length(line)==1L)
  counts[1L+as.integer(flag),] <- as.numeric(strsplit(line," +")[[1]][2:3])
}
stopifnot(identical(as.numeric(cross$n),counts[cbind(1L+cross$above27,1L+cross$above36)]))
selected <- sum(level$above_both)
line <- sprintf("double upper %d other %d",selected,nrow(level)-selected)
stopifnot(line %in% logged)
print(sizes)
print(cross)
cat(line,"\n")
write_precise(data.frame(recorded=prior_error,R=max(error),allowed=1e-10),file.path(folder,"29pr13_roundoff.tsv"))

