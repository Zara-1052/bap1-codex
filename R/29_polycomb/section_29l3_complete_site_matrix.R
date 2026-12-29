# 29_polycomb/section_29l3_complete_site_matrix.R
# Can the 4,752-site response matrix and every held-out assignment be reconstructed together?
# Unit    one active H2AK119ub-gaining summit with separate measurement, selection and follow-up fields
# Inputs  29j01 matched relative data, 29l0–2 connected measurements and fits, 29m1 connected DNA keys
# Outputs 29_polycomb/tables/rebalance/ complete R input matrices, assay and rotation keys and round-trip receipt
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29l3_complete_site_matrix.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/four_groups.R")
source("29_polycomb/cross_design.R")
source("29_coding/gene_regions.R")
source("shared/decimal_input.R")
out <- "29_polycomb/tables/rebalance"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
root <- "29_polycomb/tables/four_groups/connected"
measured <- readRDS("29_polycomb/tables/connected/four_input.rds")
classified <- readRDS("29_joint/tables/matched_relative.rds")
fit <- readRDS(file.path(root,"main.rds"))
plan <- fread(file.path(root,"plan.tsv"),dec=".",colClasses=list(character=c("choose_m","choose_k","baseline_k_ids","verify_k")))
assigned <- fread(file.path(root,"methyl_disjoint_main_assignments.tsv.gz"))
keys <- as.data.table(tsv_decimal("29_polycomb/tables/methyl/connected/methyl_keys_main.tsv"))
columns <- c("k36me2_ctrl","k36me2_change","k36me3_ctrl","k36me3_change","initial_rna","held_rna",
             "hidden","baseline_k","window_ctrl")
stopifnot(identical(keys$landmark,measured$signals$landmark),identical(classified$landmark,keys$landmark),
       identical(measured$sites$landmark,keys$landmark),all(keys$center==classified$center),
       all(keys$chrom==classified$chrom),!anyDuplicated(keys$landmark))

# 29l3.1  Restore all 507 columns without admitting extra covariates ----
# Most measurements in this object were exploratory readouts. A
# separate explicit list in 29l1 governs which can enter the fit.
# Full peaks and centered measurement windows carry different endpoints.
d <- cbind(classified,measured$sites[,..columns])
follow <- measured$follow
common <- setdiff(fit$common,"baseline_m")
stopifnot(!anyDuplicated(names(d)),ncol(d)==507L,all(d$baseline_k==0),
    all(is.finite(as.matrix(d[,..common]))),is.logical(d$historic_gain))
print(d[1:3,.(landmark,chrom,start,end,center,early,k36,k36me2_change,initial_rna)])
print(keys[1:3,.(landmark,chrom,start,end,center)])
print(colnames(follow))
saveRDS(d,file.path(out,"d.rds"))
saveRDS(follow,file.path(out,"follow.rds"))
saveRDS(measured$signals,file.path(out,"arrays.rds"))
write_precise(keys,file.path(out,"keys.tsv"))
write_precise(measured$samples,file.path(out,"libraries.tsv"))
stopifnot(identical(as.data.frame(readRDS(file.path(out,"d.rds"))),as.data.frame(d)),
    identical(as.data.frame(readRDS(file.path(out,"follow.rds"))),as.data.frame(follow)),
    identical(readRDS(file.path(out,"arrays.rds")),measured$signals))

# 29l3.2  Reselect the groups using only the bound input measurements ----
# A different baseline control is chosen in each rotation. Confirm
# all four arm counts and the first full fit of each me1 split.
x <- readRDS(file.path(out,"d.rds"))
measurements <- readRDS(file.path(out,"arrays.rds"))
design <- readRDS(file.path(out,"follow.rds"))
comparisons <- rotations <- list()
outcomes <- c("selected_m","selected_k","checked_m","checked_k","baseline_m","baseline_k","ub_d","ac_d")
within_m <- c("selected_m","selected_m_sq")
within_k <- c("selected_k","selected_k_sq")
for (i in seq_len(nrow(plan))) {
  choice <- group_features(x,measurements$m,measurements$k,plan[i])
  sets <- choice$data
  registered <- assigned[split==plan$split[i] & fold==plan$fold[i]]
  registered <- registered[match(fit$arms,group)]
  stopifnot(nrow(registered)==4L,all(registered$n==tabulate(sets$group+1L,nbins=4L)))
  rotations[[i]] <- choice$keys
  if (plan$fold[i]==0L) {
    result <- balance(sets,sets$group,fit$common,within_m,within_k,min_ess=40)
    predicted <- crossprod(result$weights,as.matrix(sets[,..outcomes]))
    reference <- as.matrix(registered[,..outcomes])
    gap <- max(abs(predicted-reference))
    stopifnot(gap<1e-8)
    comparisons[[i]] <- data.table(split=plan$split[i],fold=0L,min_ess=min(1/colSums(result$weights^2)),max_diff=gap)
  }
}
rotation <- rbindlist(rotations)
write_precise(rotation,file.path(out,"rotations.tsv"))
print(rbindlist(comparisons))
write_precise(rbindlist(comparisons),file.path(out,"refit_checks.tsv"))
meta <- list(n=nrow(d),columns=names(d),common=fit$common,within_u=within_m,within_k=within_k,
   group_order=c("ctrl","mut"),arms=fit$arms,axes=c("site","genotype","sample"),verified=nrow(rotation))
saveRDS(meta,file.path(out,"meta.rds"))
products <- c("arrays.rds","d.rds","follow.rds","keys.tsv","libraries.tsv","meta.rds","rotations.tsv")
paths <- file.path(out,products)
inventory <- data.table(name=products,bytes=file.size(paths),sha256=fingerprint(paths))
write_precise(inventory,file.path(out,"inventory.tsv"))
cat(nrow(d),"sites,",ncol(d),"fields and",nrow(rotation),"assignment plans saved in",out,"\n")
