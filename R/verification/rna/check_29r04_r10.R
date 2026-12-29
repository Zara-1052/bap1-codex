# Rscript verification/rna/check_29r04_r10.R
# Native R fits and the independent refit using the original likelihood
# routine. Preserve all native differences, including sparse gene ties.
source("verification/rna/within_checks.R")
source("29_within_rna/position_estimates.R")
sets <- list(models=c("support","balance","effects","samples","genes","weights"),
             sensitivity=c("annotation","leakage","restriction_support","restriction_failures",
                "distribution","restriction_samples","influence","influence_genes","decomposition"))
refitted <- c("support","effects","samples","genes","restriction_support","distribution","restriction_samples")
raw <- exact <- list()
for (stage in names(sets)) for (label in sets[[stage]]) {
  raw[[label]] <- within_check(label,tables)
  if (label %in% refitted) exact[[label]] <- within_check(label,historical)
}
original <- file.path(within_replay,"count_history")
for (label in c("validation",rna_labels))
  exact[[paste0("collect_",label)]] <- within_check(label,tables,original,"replayed_collection")
for (label in c("annotation","leakage")) {
  early <- "../investigations/polycomb/earlier/within_rna"
  recovered <- file.path(within_replay,"sensitivity_history")
  exact[[paste0("first_",label)]] <- within_check(label,tables,early,"first")
  exact[[paste0("error_",label)]] <- within_check(label,tables,recovered,"replayed_failure")
}

# Compare the full matrices calculated by R with the independently
# intercepted inputs for all 416 models. Exact high and low membership
# and order are critical to the sign comparison.
# The trace TSVs contain shortest round-trip decimals. The default
# fread parser loses a final bit in a few fields. Check the binary
# values with an exact round-trip text decoder as well.
pd <- reticulate::import("pandas",convert=FALSE)
round_trip <- function(path)
  as.data.table(reticulate::py_to_r(pd$read_csv(path,sep="\t",float_precision="round_trip")))
draws <- as.matrix(fread(file.path(tables,"chromosome_draws.tsv.gz")))
hash_draw <- within_hash(t(draws))
models <- readRDS(file.path(tables,"library_designs.rds"))
d <- readRDS("29_coding/tables/profiles_initial_map30.rds")$blocks
precision <- designs <- gene_checks <- list()
for (stage in names(sets)) {
  dir <- file.path(within_replay,stage)
  original_draws <- fread(file.path(dir,"chromosomes.tsv"))
  stopifnot(identical(names(original_draws),colnames(draws)),all(as.matrix(original_draws)==draws))
  for (id in names(models)) {
    if (stage=="sensitivity" && !startsWith(id,"RNA")) next
    ref <- fread(file.path(dir,paste0("design_",id,".tsv")),header=TRUE)
    X <- models[[id]]
    stopifnot(identical(rownames(X),ref$key),ncol(X)==ncol(ref)-1L)
    designs[[length(designs)+1L]] <- data.table(panel=stage,first=id,rows=nrow(X),columns=ncol(X),
                                               different=sum(X!=as.matrix(ref[,-1L])))
  }
  original <- round_trip(file.path(dir,"input_weights.tsv.gz"))
  weights <- readRDS(file.path(historical,if (stage=="models") "primary_weights.rds" else "sensitivity_weights.rds"))
  file <- if (stage=="models") "gene_contributions.tsv.gz" else "restriction_contributions.tsv.gz"
  all_ref <- round_trip(file.path(dir,"contributions.tsv.gz"))
  all_historical <- round_trip(file.path(historical,file))
  all_native <- round_trip(file.path(tables,file))
  stopifnot(identical(all_native$id,all_ref$id),identical(all_historical$id,all_ref$id),
            identical(all_native$index,all_ref$index),identical(all_historical$index,all_ref$index))
  keys <- fread(file.path(dir,"keys.tsv"))
  description <- fread(file.path(dir,"draws.tsv"))
  native_weight <- fread(file.path(tables,if (stage=="models") "within_rna_weights.tsv.gz" else "restriction_weights.tsv.gz"))
  delta <- all_native$local_difference-all_ref$local_difference
  historical_delta <- all_historical$local_difference-all_ref$local_difference
  checked <- data.table(index=all_ref$index,abs_native=abs(delta),abs_historical=abs(historical_delta),
     changed=sign(all_native$local_difference)!=sign(all_ref$local_difference),
     wrong=sign(all_historical$local_difference)!=sign(all_ref$local_difference),
     magnitude=pmax(abs(all_native$local_difference),abs(all_ref$local_difference)))
  totals <- checked[,.(genes=.N,native_max=max(abs_native),historical_max=max(abs_historical),
      native_signs=sum(changed),historical_signs=sum(wrong),largest_change=max(c(0,magnitude[changed]))),by=index]
  gene_checks[[stage]] <- cbind(keys,totals)
  stamp <- if (stage=="models") paste(keys$driver,keys$minimum_bp) else paste(keys$driver,keys$exclude)
  for (spec in names(weights)) {
    part <- strsplit(spec," ",fixed=TRUE)[[1L]]
    col <- if (stage=="models") "minimum_bp" else "exclude"
    get_weight <- function(table) restore_positions(d,table[driver==part[1L] & get(col)==part[2L]])
    a <- get_weight(original)
    b <- get_weight(native_weight)
    exact_w <- weights[[spec]]
    group <- gene_terms(d,exact_w)$genes
    chrom <- group$chrom
    stopifnot(identical(group$id,gene_terms(d,b)$genes$id))
    requests <- description[stamp==spec]
    hash_codes <- within_hash(match(chrom,colnames(draws))-1L)
    stopifnot(nrow(requests)>0,all(requests$n==nrow(group)),all(requests$codes==hash_codes),
              all(requests$sample==hash_draw),all((a==0)==(b==0)))
    precision[[length(precision)+1L]] <- data.table(panel=stage,comparison=spec,requests=nrow(requests),
       genes=nrow(group),nonzero=sum(a>0),largest_native=max(abs(a-b)),
       largest_historical=max(abs(a-exact_w)),changed=sum(a!=exact_w),sample=hash_draw,codes=hash_codes)
  }
}
design <- rbindlist(designs)
comparisons <- rbindlist(precision)
genes <- rbindlist(gene_checks,idcol="panel",fill=TRUE)
write_precise(design,"verification/rna/29r_designs.tsv")
write_precise(comparisons,"verification/rna/29r_weights.tsv")
write_precise(genes,"verification/rna/29r_directions.tsv")
print(genes[,.(models=.N,genes=sum(genes),native=sum(native_signs),historical=sum(historical_signs),
      native_max=max(native_max),historical_max=max(historical_max),largest_changed=max(largest_change)),by=panel])
print(comparisons[,.(requests=sum(requests),maximum_native=max(largest_native),
                   maximum_historical=max(largest_historical),changed=sum(changed)),by=panel])
stopifnot(!any(design$different>0),sum(comparisons$requests)==416L,
          max(comparisons$largest_native)<1e-12)
strict <- do.call(rbind,unname(raw))
write.table(strict,"verification/rna/29r_native.tsv",sep="\t",row.names=FALSE,quote=FALSE)
print(strict[!strict$pass,c("table","field","rows","outside","decision","max_abs")])
if (any(!strict$pass)) warning("Exact native gene directions differ. See 29r_directions.tsv.")
write_checks(do.call(rbind,unname(exact)),"verification/rna/29r_historical.tsv")
stopifnot(!any(genes$historical_signs>0),max(genes$historical_max)<1e-12,
          all(strict$field[!strict$pass] %in% c("n_negative","n_positive","negative_mass","local_difference")))
