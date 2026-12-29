# Rscript verification/rna/check_29t20.R
# Verify every resampled spot and every count before comparing error
# summaries. Chromosome totals use the same 1e-8 + 1e-10 relative
# tolerance as in 29t16. Q² increments and means use 1e-10.
source("verification/rna/takei_checks.R")
source("29_takei/equal_spot_depth.R")
proof <- fread(file.path(panel_source,"takei_depth_inputs.tsv"))
stopifnot(proof$draws==n_draws,proof$seed==sampling_seed,!proof$threshold_inclusive,
          proof$sha==digest_file(proof$path),proof$bytes==file.size(proof$path))
prior <- read_npz(proof$path)$sums
recreated <- readRDS(file.path(transfer,"equal_depth.rds"))
values <- aperm(recreated,c(5L,4L,3L,1L,2L))
stopifnot(identical(dim(values),dim(prior)))
print(dim(values))
missing <- which(values!=prior,arr.ind=TRUE)
if (nrow(missing)) { print(head(missing)); stop("Different spot or marker totals") }
cat(length(values),"sampled integer entries exact\n")
checks <- list()
for (stage in c("earlier_depth","depth")) {
  directory <- file.path(takei_replay,stage)
  reconstructed <- read_npz(file.path(directory,"equal_depth.npz"))$sums
  stopifnot(all(reconstructed==prior))
  checks[[stage]] <- compare_sheet(read_panel_check(file.path(transfer,"spot_identities.tsv")),
      read_panel_check(file.path(directory,"spot_ids.tsv")),paste(stage,"ordered_spots"),atol=0,rtol=0)
}
checks$cells <- takei_table("depth_sampled_cells.tsv.gz",atol=0,rtol=0)
draws <- as.matrix(fread(file.path(transfer,"depth_chromosome_draws.tsv.gz")))
record <- check_multinomial(draws,"depth_fit",sampling_seed)
print(record)
stopifnot(record$changed==0L)
for (name in c("depth_per_draw.tsv","depth_per_chrom.tsv.gz","depth_summary.tsv"))
  checks[[name]] <- takei_table(name,atol=if (grepl("per_chrom",name)) 1e-8 else 1e-10,
     rtol=1e-10,signed=c("advantage","gain","other_gain","full","balanced","difference","low",
                        "high","diff_low","diff_high","min_draw","max_draw","granule_gain"))
write_checks(do.call(rbind,unname(checks)),"verification/rna/29t20.tsv")
files <- list.files(takei_replay,pattern="^receipts[.]tsv$",recursive=TRUE,full.names=TRUE)
replay <- rbindlist(lapply(files,function(file) {
  x <- fread(file)
  x[,stage:=basename(dirname(file))]
  x
}))
stopifnot(all(replay$identical))
write_precise(replay,"verification/rna/29t_sources.tsv")
cat(nrow(replay),"source tables match the archived bytes after decompression\n")
