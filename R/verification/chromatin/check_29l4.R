source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_polycomb/tables/four_groups/connected"
main <- readRDS(file.path(out,"main.rds"))
direct <- readRDS(file.path(out,"direct.rds"))
cols <- setdiff(direct$common,main$common)
stopifnot(length(cols)==44L,identical(main$m,direct$m),identical(main$k,direct$k))
for (label in c("ac","ub")) {
  n <- if (label=="ac") 10L else 12L
  raw <- as.matrix(direct$d[,paste0("cpm_",label,0:(n-1L)),with=FALSE])
  logged <- as.matrix(direct$d[,paste0("log_",label,0:(n-1L)),with=FALSE])
  stopifnot(max(abs(logged-log2(raw+.25)))<1e-13)
  stopifnot(max(abs(rowMeans(raw[,1:(n/2)])-direct$follow[[paste0(label,"_control_counts")]]))<1e-12)
}
groups <- function(type) readRDS(file.path(out,paste0("methyl_disjoint_",type,"_groups.rds")))
stopifnot(identical(groups("main"),groups("direct")))
scores <- new("methyl_disjoint_direct_balance.tsv")
support <- new("methyl_disjoint_direct_unsupported.tsv")
stopifnot(nrow(scores)==288L,!nrow(support),all(scores$minimum_ess>=40),
          max(scores$max_smd)<1e-6,max(scores$maximum_weight)<=.35)
observed <- new("methyl_disjoint_direct_assignments.tsv.gz",chars=c("choose_m","choose_k","baseline_k_ids","verify_k"))
w <- new("methyl_disjoint_direct_weights.tsv.gz")
validation <- list()
for (level in -1:7) {
  x <- w[split==level]
  mass <- as.matrix(x[,main$arms,with=FALSE])
  stopifnot(identical(x$landmark,main$d$landmark),max(abs(colSums(mass)-1))<1e-10)
  fields <- as.matrix(direct$d[,cols,with=FALSE])
  matched <- crossprod(mass,fields)
  # Each fold constrains equality of the raw and log measurements,
  # so their averages must remain equal after pooling.
  residual <- max(apply(matched,2L,function(y)diff(range(y))))
  stopifnot(residual<1e-8)
  y <- observed
  if (level>=0L) y <- y[split==level]
  for (field in names(direct$follow)) {
    estimated <- as.vector(crossprod(mass,direct$follow[[field]]))
    actual <- vapply(main$arms,function(arm) mean(y[[field]][y$group==arm]),0)
    stopifnot(max(abs(estimated-actual))<1e-8)
  }
  validation[[as.character(level)]] <- data.table(split=level,largest_imbalance=residual)
}
print(rbindlist(validation))
write_precise(rbindlist(validation),"verification/chromatin/fields/29l4_profiles.tsv")
cat("All direct assignments checked. No archived estimate available for this additional branch.\n")
