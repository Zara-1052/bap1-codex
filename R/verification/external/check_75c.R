# Rscript verification/external/check_75c.R
# Ordering and signs before and after the +/- 1e-6 neutral region
# are tested via exact positive and negative counts. Use the 72
# thresholds for interval arithmetic (2e-11 points) and rho (2e-12).
source("verification/core/compare.R")
source("75_shared_regions/region_changes.R")
old <- "../investigations/tet_reference/results"
replay <- "verification/external/iterations/75"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/tet_reference")
data.table::setDTthreads(1L)
sets <- readRDS(file.path(common_tables,"region_sets.rds"))
ref_genes <- read_parquet(file.path(replay,"gene_sets.parquet"))
ref_peaks <- read_parquet("verification/external/iterations/71/panels.parquet")
result <- list()
members <- readRDS(file.path(common_tables,"included_ids.rds"))
chosen <- list()
set_checks <- list()
for (tag in c("WT1","WT2","both")) {
  ref <- read_parquet(file.path(retained,paste0("same_regions_",tag,".parquet")),c("id","window","support","mode"))
  for (slice in split(ref,list(ref$support,ref$mode),drop=TRUE)) {
    policy <- paste(tag,slice$support[1],slice$mode[1])
    use <- members[[policy]]
    for (name in names(use)) {
      gene <- name %in% names(ref_genes)
      mask <- if (gene) ref_genes[[name]] else ref_peaks[[name]]
      stopifnot(all(mask==sets[[name]]))
      types <- if (gene) "gene" else "core"
      measured <- slice$id[slice$window==types]
      ids <- intersect(measured,which(mask)-1L)
      if (!gene) ids <- intersect(ids,slice$id[slice$window=="flank"])
      if (!identical(as.integer(ids),as.integer(use[[name]]))) stop(policy," ",name)
      set_checks[[paste(policy,name)]] <- data.frame(policy,group=name,selected=sum(mask),measured=length(ids))
    }
  }
}
data.table::fwrite(do.call(rbind,set_checks),"verification/external/75c_members.tsv",sep="\t")
terms <- c("estimate","lo","hi")
rhos <- c("rho_raw_lab","rho_raw_pub","rho_pub_lab")
est <- read_tsv(file.path(common_tables,"same_regions.tsv.gz"))
assoc <- read_tsv(file.path(common_tables,"same_correlations.tsv.gz"))
for (control in c("WT1","WT2","both","first")) {
  if (control=="first") {
    x <- subset(est,control=="WT1" & mode!="r2",select=-control)
    y <- subset(assoc,control=="WT1" & mode!="r2",select=-control)
    a <- read_parquet(file.path(replay,"first_estimates.parquet"))
    b <- read_parquet(file.path(replay,"first_associations.parquet"))
  } else {
    x <- est[est$control==control,setdiff(names(est),"control")]
    y <- assoc[assoc$control==control,setdiff(names(assoc),"control")]
    a <- read_tsv(file.path(old,paste0("same_regions_",control,".tsv.gz")))
    b <- read_tsv(file.path(old,paste0("same_correlations_",control,".tsv")))
  }
  result[[control]] <- compare_tables(x,a,paste(control,"paired regions"),
                 c("mode","support","group","window","term"),terms,2e-11)
  result[[paste(control,"rho")]] <- compare_tables(y,b,paste(control,"gene association"),
                 c("mode","support","group","mark","minimum"),rhos,2e-12)
}
save_comparison(do.call(rbind,result),"verification/external/75c.tsv")
