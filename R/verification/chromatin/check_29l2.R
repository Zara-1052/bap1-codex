# verification/chromatin/check_29l2.R
# The four arms must pass the original checks (imbalance <= 1e-6,
# min effective size 20 or 40 and max weight 0.35). Require identical
# memberships, rank, discrete decisions and observed zeros. Allow 1e-12
# for log2 readouts and medians, 1e-9 for numerical weights and observed
# means, and 1e-9 plus 1e-10 relative for sums of squared weights (ESS).
# Solver-specific diagnostics use a separate ledger.
# Working directory: research/R
# Rscript verification/chromatin/check_29l2.R
source("verification/chromatin/compare_tables.R")
source("29_polycomb/cross_design.R")
source("29_polycomb/four_groups.R")
ref <- "../investigations/polycomb/results"
root <- file.path("29_polycomb/tables/four_groups",if(nzchar(Sys.getenv("BAP1_POLYCOMB_PANEL")))"connected" else "retained")
proof <- "verification/chromatin"
if (nzchar(Sys.getenv("BAP1_POLYCOMB_PANEL"))) {
  proof <- file.path(proof,"connected")
  dir.create(file.path(proof,"fields"),recursive=TRUE,showWarnings=FALSE)
  formals(compare_tables)$directory <- file.path(proof,"fields")
}
read_full <- function(path) fread(path,dec=".",na.strings=c("NA",""))
design <- c("choose_m","baseline_m_id","verify_m","choose_k","baseline_k_ids","verify_k")
keys <- c("split","fold")
thresholds <- c("threshold_m","threshold_k")
counts <- summary <- list()
info <- read_full(file.path(root,"methyl_disjoint_genes.tsv"))
compare_tables("29_genes",info,read_full(file.path(ref,"methyl_disjoint_genes.tsv")),"landmark",
               c("pos","log2_adult_genotype","log2_early_genotype","gene_control"),1e-12)
for (population in c("main","genes","control_A","control_B")) {
  prefix <- paste0("methyl_disjoint_",population,"_")
  paired <- function(name) {
    file <- paste0(prefix,name)
    list(old=read_full(file.path(ref,file)),new=read_full(file.path(root,file)))
  }
  p <- paired("balance.tsv")
  fields <- c(keys,design,thresholds,"n_terms","rank","converged","dual_value","minimum_ess","maximum_weight")
  compare_tables(paste0("29_fit_",population),p$new[,..fields],p$old[,..fields],keys,
          c(thresholds,"dual_value","minimum_ess","maximum_weight"),1e-9,1e-10,
          list(minimum_ess=if(population=="genes") 20 else 40,maximum_weight=.35))
  compare_tables(paste0("29_thresholds_",population),p$new[,c(keys,thresholds),with=FALSE],
          p$old[,c(keys,thresholds),with=FALSE],keys,thresholds,1e-12)
  stopifnot(all(p$new$max_smd<=1e-6),all(p$new$final_gradient<=1e-8))
  flags <- c(keys,"iterations","bfgs_success","bfgs_status","bfgs_message","n_refine","status","message",
             "final_gradient","max_weight_change","max_smd")
  summary[[population]] <- merge(p$new[,..flags],p$old[,..flags],by=keys,suffixes=c("_R","_scipy"))
  assignments <- paired("assignments.tsv.gz")
  grouping <- c(keys,"group")
  measured <- setdiff(names(assignments$old),c(keys,design,"group","n","ess"))
  compare_tables(paste0("29_outcomes_",population),assignments$new[,!"ess"],assignments$old[,!"ess"],
        grouping,measured,1e-9,thresholds=list(checked_m=0,checked_k=0))
  compare_tables(paste0("29_effective_",population),assignments$new[,.(split,fold,group,ess)],
        assignments$old[,.(split,fold,group,ess)],grouping,"ess",1e-9,1e-10)
  weights <- paired("weights.tsv.gz")
  arms <- c("lowM_lowK","lowM_highK","highM_lowK","highM_highK")
  compare_tables(paste0("29_weights_",population),weights$new,weights$old,c("landmark","split"),
    arms,1e-9,thresholds=setNames(rep(list(0),4L),arms))
  unsupported <- paired("unsupported.tsv")
  stopifnot(nrow(unsupported$new)==0L,nrow(unsupported$old)==0L)
  panel <- readRDS(file.path(root,paste0(population,".rds")))
  groups <- readRDS(file.path(root,paste0(prefix,"groups.rds")))
  stopifnot(identical(rownames(groups),panel$d$landmark))
  reference <- p$old[order(split,fold)]
  # Independently reconstruct groups using each archived list of IDs
  # and thresholds. A tied observation belongs to the low group.
  for (j in seq_len(nrow(reference))) {
    r <- reference[j]
    m <- pair_ids(r$choose_m)
    k <- pair_ids(r$choose_k)
    a <- rowMeans(panel$m[,2L,m])-rowMeans(panel$m[,1L,m])
    b <- rowMeans(panel$k[,2L,k]-panel$k[,1L,k])
    assigned <- 2L*(a>r$threshold_m)+(b>r$threshold_k)
    if(!all(groups[,j]==assigned)) stop("Threshold crossing ",population," assignment ",j)
    counts[[paste(population,j)]] <- data.table(population,j,n=length(a),ties_m=sum(a==median(a)),ties_k=sum(b==median(b)),
                                                mismatched=sum(groups[,j]!=assigned))
  }
}
solver <- rbindlist(summary,idcol="population")
print(solver[,.(fits=.N,initial_flags=sum(bfgs_success_R!=bfgs_success_scipy),
                 iteration_differences=sum(iterations_R!=iterations_scipy),
                 max_residual=max(max_smd_R)),by=population])
fwrite(solver,file.path(proof,"29_native_solver.tsv.gz"),sep="\t")
fwrite(rbindlist(counts),file.path(proof,"29_rotations.tsv"),sep="\t")
keys_out <- "29_polycomb/tables/methyl"
for (p in c("main","genes")) {
  file <- paste0("methyl_keys_",p,".tsv")
  fresh <- read_full(file.path(keys_out,file))
  old <- read_full(file.path(ref,file))
  stopifnot(identical(unname(tools::md5sum(file.path(keys_out,file))),unname(tools::md5sum(file.path(ref,file)))))
  compare_tables(paste0("29_keys_",p),fresh,old,"landmark")
  if (nzchar(Sys.getenv("BAP1_POLYCOMB_PANEL"))) {
    connected <- read_full(file.path(keys_out,"connected",file))
    stopifnot(identical(connected$landmark,old$landmark))
    compare_tables(paste0("29_connected_keys_",p),connected,old,"landmark",arms,
                   1e-9,thresholds=setNames(rep(list(0),4L),arms))
  }
  compare_tables(paste0("29_reestimated_",p),read_full(file.path(keys_out,"refit",file)),old,"landmark",arms,
                 1e-9,thresholds=setNames(rep(list(0),4L),arms))
}
compare_tables("29_key_sources",file.path(keys_out,"methyl_keys_sources.tsv"),file.path(ref,"methyl_keys_sources.tsv"),"file")
bins <- read_full(file.path(keys_out,"rna_bin_keys.tsv"))
stopifnot(sum(is.na(bins$old_row))==119L,!anyNA(bins$bin_row))
if (nzchar(Sys.getenv("BAP1_POLYCOMB_PANEL"))) {
  compare_tables("29_connected_bin_keys",read_full(file.path(keys_out,"connected","rna_bin_keys.tsv")),bins,"landmark")
  map <- read_full(file.path(keys_out,"connected","methyl_keys_sources.tsv"))
  lookup <- file.path(root,map$file)
  lookup[map$file %in% c("joint_sites_all.tsv.gz","timing_genes.tsv.gz")] <-
    file.path(Sys.getenv("BAP1_POLYCOMB_PANEL"),map$file[map$file %in% c("joint_sites_all.tsv.gz","timing_genes.tsv.gz")])
  where <- startsWith(map$file,"methyl_keys_")
  lookup[where] <- file.path(keys_out,"connected",map$file[where])
  stopifnot(all(map$sha256==vapply(lookup,digest::digest,"",file=TRUE,algo="sha256",serialize=FALSE)))
}
cat("Verified all eight splits, all 36 folds and both exported keys including 119 restored RNA coordinates\n")
