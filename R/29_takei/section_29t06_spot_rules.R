# 29_takei/section_29t06_spot_rules.R
# Which spot exclusions could account for the published denominators?
# Unit is a candidate inclusion rule within a cell type and 200 kb region.
# Inputs are the 29t01 and 29t03 labels, the original fields, and 29t02.
# Outputs are tables/fraction_rules.tsv, fraction_regions.tsv.gz and
# fraction_denominators.tsv. Candidate rules were suggested by discrepancies.
# Working directory is research/R
# Rscript 29_takei/section_29t06_spot_rules.R

library(data.table)
setDTthreads(3L)
source("29_takei/spot_groups.R")
study <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/takei")
out <- "29_takei/tables"
fields <- fread(file.path(out,"fields.tsv"))
singlets <- readRDS(file.path(out,"singlets.rds"))
loci <- readRDS(file.path(out,"loci.rds"))
bins <- readRDS(file.path(out,"bins.rds"))
grid <- profile_grid(bins)
published <- readRDS(file.path(out,"median.rds"))
fraction <- readRDS(file.path(out,"fraction.rds"))
stopifnot(identical(grid$cell_type,published$cell_type),identical(grid$bin_id,published$bin_id),
          identical(grid$cell_type,fraction$cell_type),identical(grid$bin_id,fraction$bin_id))

# 29t06.1  Count candidates within each field ----
# A cell number only identifies a nucleus within a given field. Consider
# positive radial distances, cluster assignment and repeated measurements
# of the same locus before imposing a depth cutoff.
rule_counts <- function(path,local_cells,loci,bins,n_groups) {
  x <- field_positions(path,local_cells,loci,bins)
  positions <- read_parquet(path,position_fields)
  take <- which(!is.na(x$region))
  d <- x[take]
  ids <- d$region
  radial <- positions$n_rad_score[take]
  distance <- positions[["n_per_dist(um)"]][take]
  allele <- d$dbscan_ldp_nbr_allele
  count <- function(eligible) tabulate(ids[eligible],n_groups)
  tally <- list(all=tabulate(ids,n_groups),inside=count(distance>0),rad_below_one=count(radial<1),
                rad_positive=count(radial>0),assigned=count(allele>=0),
                assigned_one_based=count(allele>0),primary_two=count(allele==0 | allele==1))
  cat("Nuclear distance",range(distance),"radial score",range(radial),"\n")
  print(head(sort(table(allele),decreasing=TRUE),9L))

  # Dropping all duplicate keys is a different proposal from keeping
  # the first appearance of each key. Test both on original file order.
  keys <- list(probe=c("cellID","locus_index"),
               allele_probe=c("cellID","locus_index","dbscan_ldp_nbr_allele"),
               allele_bin=c("cellID","bin_number","dbscan_ldp_nbr_allele"))
  for (definition in names(keys)) {
    columns <- keys[[definition]]
    first <- !duplicated(d,by=columns)
    unique_spot <- first & !duplicated(d,by=columns,fromLast=TRUE)
    tally[[paste0("first_",definition)]] <- count(first)
    tally[[paste0("single_",definition)]] <- count(unique_spot)
    tally[[paste0("first_assigned_",definition)]] <- count(first & allele>=0)
  }

  # Require enough raw spots or distinct measured probe loci per cell.
  depth <- d[,.(spots=.N,marked=uniqueN(locus_index)),by=cellID]
  index <- match(d$cellID,depth$cellID)
  for (metric in c("spots","marked")) {
    values <- depth[[metric]][index]
    for (minimum in c(1000L,2000L,2500L,3000L,4000L,5000L,6000L)) {
      tally[[paste0(metric,"_at_least_",minimum)]] <- count(values>=minimum)
    }
  }
  as.matrix(as.data.table(tally))
}

counts <- NULL
for (i in seq_len(nrow(fields))) {
  path <- file.path(study,"spots",fields$file[i])
  r <- fields$rep[i]
  f <- fields$fov[i]
  block <- rule_counts(path,singlets[rep==r & fov==f],loci,bins,nrow(grid))
  counts <- if (is.null(counts)) block else counts+block
  cat(basename(path),"all and assigned cumulative counts",colSums(counts[,c("all","assigned")]),"\n")
}
regional <- cbind(grid[,.(cell_type,bin_id)],published[,.(edge_total)],as.data.table(counts))
write_precise(regional,file.path(out,"fraction_regions.tsv.gz"))

# 29t06.2  Recover integer marker totals from the published fractions ----
# If a supplied denominator really belongs to all these fractions, each
# fraction times that count must be an integer up to text rounding.
denominators <- list()
for (cell in unname(ensemble)) {
  i <- which(regional$cell_type==cell)
  totals <- list(edge=regional$edge_total[i],medians=regional$all[i])
  for (method in names(totals)) {
    implied <- as.matrix(fraction[i,..channels])*totals[[method]]
    error <- abs(implied-round(implied))
    denominators[[paste(cell,method)]] <- data.table(cell=cell,source=method,n=nrow(error),
             all_integer=sum(rowSums(error>=1e-7)==0),entries=length(error),
             integer=sum(error<1e-7),worst=max(error))
  }
}
print(rbindlist(denominators))
write_precise(rbindlist(denominators),file.path(out,"fraction_denominators.tsv"))

# 29t06.3  Require agreement by region, including all five populations ----
diagnostics <- list()
for (cell in unname(ensemble)) {
  i <- which(regional$cell_type==cell)
  orig <- regional$all[i]
  expected <- regional$edge_total[i]
  diagnostics[[cell]] <- rbindlist(lapply(colnames(counts),function(rule) {
    observed <- counts[i,rule]
    delta <- observed-expected
    removed <- orig-observed
    rho <- if (uniqueN(removed)>1L) cor(orig-expected,removed,method="spearman") else NA_real_
    data.table(cell_type=cell,test=rule,expected=sum(expected),observed=sum(observed),
      equal=sum(delta==0),larger=sum(delta>0),smaller=sum(delta<0),max_abs=max(abs(delta)),
      l1=sum(abs(delta)),correlation_removed=rho)
  }))
}
diagnostics <- rbindlist(diagnostics)
print(diagnostics[,.(largest_disagreement=max(max_abs),total_disagreement=sum(l1)),by=test][order(total_disagreement)][1:6])
write_precise(diagnostics,file.path(out,"fraction_rules.tsv"))
cat("Saved candidate rules and per-region counts in",out,"\n")

