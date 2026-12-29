# 29_takei/section_29t20a_sample_cell_pairs.R
# Could a larger number of nuclei and spots explain stronger granule prediction?
# Unit    One pair of cells per biological replicate, field, draw and comparison.
# Inputs  29t01–03 metadata, 29t05–07 reconstructed denominators, seven
#         retained singlet DNA spot Parquets and allele-cluster assignments.
# Outputs 29_takei/tables/transfer/ equal_depth.rds, takei_depth_sampled_cells.tsv.gz,
#         exact selected-row receipts and threshold diagnostics.
# From research/R in mariner_env run
# Rscript 29_takei/section_29t20a_sample_cell_pairs.R

library(data.table)
setDTthreads(1L)
source("29_takei/equal_spot_depth.R")
out <- transfer
spot_dir <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/takei/spots")
fields <- fread(file.path(takei_root,"fields.tsv"))
bins <- readRDS(file.path(takei_root,"bins.rds"))
original <- fread(file.path(takei_root,"reconstruction_median.tsv"))
assigned <- fread(file.path(takei_root,"assigned_markers.tsv"))
groups <- c("Granule",competitors)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
n_bin <- nrow(bins)
fields_to_use <- c("cellID","leiden","bin_number","dbscan_ldp_nbr_allele",primary_channels)

# 29t20a.1  Determine the spot population before matching depth ----
# The first sampling proposal required all-spot threshold counts to
# recover the released fractions. Both cutoffs fail there. Test the
# assigned-spot denominator in the same 27 marker and cell combinations.
all_counts <- original[marker %in% primary_channels & cell %in% groups]
inside <- assigned[marker %in% primary_channels & cell %in% groups]
stopifnot(nrow(all_counts)==nrow(inside),nrow(inside)==length(groups)*length(primary_channels))
rules <- rbind(all_counts[,.(panel="all",n=sum(n),strict=sum(frac_strict),inclusive=sum(frac_inclusive))],
               inside[,.(panel="assigned",n=sum(n),strict=sum(strict),inclusive=sum(inclusive))])
print(rules)
inclusive <- if (sum(inside$strict)==sum(inside$n)) FALSE else
             if (sum(inside$inclusive)==sum(inside$n)) TRUE else stop("No recovered threshold rule")
write_precise(rules,file.path(out,"depth_threshold_rules.tsv"))

# 29t20a.2  Sample independently by field and alternative population ----
# Take the smaller cell count in each pair of populations. Within the
# field, order the selected cells by available spot count. For each
# pair draw the smaller spot count without replacement on either side.
sample_field <- function(i) {
  record <- fields[i]
  file <- file.path(spot_dir,record$file)
  stopifnot(sha256(file)==record$sha)
  d <- as.data.table(read_parquet(file,fields_to_use))
  stopifnot(nrow(d)==record$rows)
  d[,cell_type:=unname(cell_types[as.character(leiden)])]
  d <- d[bin_number>=0L & cell_type %in% groups & dbscan_ldp_nbr_allele>0L]
  stopifnot(nrow(d)>0L,all(d$bin_number<n_bin))
  totals <- array(0L,dim=c(n_bin,length(primary_channels)+1L,2L,n_draws,length(competitors)),
      dimnames=list(bin_id=bins$bin_id,channel=c("spots",primary_channels),
                    population=c("Granule","other"),draw=as.character(0:(n_draws-1L)),alternative=competitors))
  ledger <- hashes <- list()
  for (alternative in competitors) {
    frame <- pair_roster(d,alternative,inclusive)
    for (draw in 0:(n_draws-1L)) {
      selected <- sample_pairs(frame,alternative,draw,record$rep,record$fov)
      ledger[[length(ledger)+1L]] <- selected$pairs
      for (arm in 1:2) {
        rows <- selected$rows[[arm]]
        totals[,,arm,draw+1L,alternative] <- spot_totals(frame,rows,n_bin)
        hashes[[length(hashes)+1L]] <- data.table(rep=record$rep,fov=record$fov,
             contrast=alternative,draw=draw,arm=arm-1L,n=length(rows),row_sha=spot_hash(rows-1L),
             bin_sha=spot_hash(frame$bin[rows]))
      }
    }
    cat(record$file,alternative,frame$num,"cell pairs per draw\n")
  }
  list(totals=totals,pairs=rbindlist(ledger),identity=rbindlist(hashes))
}

# 29t20a.3  Sum integer counts before taking any threshold fractions ----
# The twelve repetitions change sampled cells and spots. Only two
# biological replicates are represented. Keep field IDs in every pair.
samples <- parallel::mclapply(seq_len(nrow(fields)),sample_field,mc.cores=workers)
failed <- which(!vapply(samples,is.list,TRUE))
if (length(failed)) stop("Field ",fields$file[failed[1L]]," ",samples[[failed[1L]]])
counts <- Reduce("+",lapply(samples,"[[","totals"))
stopifnot(all(apply(counts[,1L,1L,,],c(2L,3L),sum)==apply(counts[,1L,2L,,],c(2L,3L),sum)))
pairs <- rbindlist(lapply(samples,"[[","pairs"))
print(pairs[,.(n=.N,spots=sum(spots)),by=.(contrast,draw)][order(contrast,draw)])
setnames(pairs,"draw","repeat")
write_precise(pairs,file.path(out,"takei_depth_sampled_cells.tsv.gz"))
write_precise(rbindlist(lapply(samples,"[[","identity")),file.path(out,"spot_identities.tsv"))
saveRDS(counts,file.path(out,"equal_depth.rds"))
cat("Saved",nrow(pairs),"cell pairs and",length(counts),"integer counts in",out,"\n")
