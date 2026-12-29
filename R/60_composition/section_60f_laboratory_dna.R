# 60_composition/section_60f_laboratory_dna.R
# Can the same atlas comparison be made using both releases of laboratory DNA?
# Unit    One common CpG and one laboratory pool, in percentage points
# Inputs  01b site grid, 01c adult integer counts and 60d dyad alignment
# Outputs 60_composition/lab/*.bin, tables/{late_export_available.rds,lab_samples.tsv,lab_coverage.tsv}
# From research/R in mariner_env run   Rscript 60_composition/section_60f_laboratory_dna.R

source("60_composition/library_grid.R")
out <- "60_composition/tables"
dir.create("60_composition/lab",showWarnings = FALSE,recursive = TRUE)
pools <- dna_pools()
early <- subset(pools,stage == "P12")
adult <- subset(pools,stage == "adult")
grid <- readRDS(file.path(out,"atlas_grid.rds"))
support <- read.delim(file.path(out,"atlas_grid.tsv"))
aligned <- read.delim("01_measurements/tables/aligned.tsv")
stopifnot(identical(adult$condition,rep(c("control","mutant"),each = 4L)),
          identical(early$condition,adult$condition),all(adult$batch == rep(1:2,4)),
          identical(adult$sex,rep(c("female","male"),each = 2L,times = 2L)))
sample <- data.frame(label = pool_labels,adult,early_id = early$sample_id)
print(sample)
readr::write_tsv(sample,file.path(out,"lab_samples.tsv"),num_threads = 1)

# 60f.1  Recover the two adult units on the same dyads
# sum uses classified 5mCG + 5hmCG from the earlier tracks. mod uses all
# modified CG divided by modified + unmodified in the later integer export.
# Use the P12 bulk template and separate adult 5hmCG for later controls.
# Append chromosome vectors sequentially so no full genome matrix is needed.
measure <- function() {
  labels <- c("sum","mod","P12","h")
  handles <- lapply(labels,function(kind) lapply(1:8,function(i) file(laboratory_path(kind,i),"wb")))
  names(handles) <- labels
  on.exit(for (panel in handles) for (connection in panel) close(connection))
  availability <- list()
  results <- list()
  for (i in seq_along(autosomes)) {
    chr <- autosomes[i]
    sites <- read_sites(chr)
    counts <- read_counts("adult",chr)
    old <- sites$common
    after <- sum(support$all_sites[seq_len(i)])
    rank <- grid$slot[seq.int(after-support$all_sites[i]+1L,after)]
    stopifnot(identical(old,!is.na(rank)),identical(dimnames(counts)[[2]],adult$sample_id),
              identical(dimnames(sites$milli)[[2]],c(early$sample_id,adult$sample_id)),
              all(rank[old] == seq.int(support$first[i],support$last[i])))
    m <- counts[old,,"num_modC"]
    total <- m+counts[old,,"num_C"]
    all_pools <- rowSums(total > 0L) == 8L
    availability[[i]] <- all_pools
    stopifnot(sum(!all_pools) == aligned$absent_adult_new[match(chr,aligned$chrom)])
    for (p in 1:8) {
      values <- list(sum = (sites$milli[old,p+8L,"mc"]+sites$milli[old,p+8L,"hmc"])*.1,
                     mod = 100*m[,p]/total[,p],
                     P12 = (sites$milli[old,p,"mc"]+sites$milli[old,p,"hmc"])/10,
                     h = sites$milli[old,p+8L,"hmc"]*.1)
      values$mod[!all_pools] <- NaN
      for (kind in labels) {
        percent <- float32(values[[kind]])
        valid <- is.finite(percent)
        stopifnot(all(percent[valid] >= 0),all(percent[valid] <= 100.101),
                  all(valid == if (kind == "mod") all_pools else TRUE))
        writeBin(percent,handles[[kind]][[p]],size = 4L,endian = "little")
        results[[length(results)+1L]] <- data.frame(chrom = chr,kind,pool = pool_labels[p],
          measured = sum(valid),absent = sum(!valid),mean_pp = mean(percent[valid]))
      }
    }
    cat(chr,sum(old),"dyads,",sum(!all_pools),"missing from at least one adult pool\n")
  }
  list(available = unlist(availability,use.names = FALSE),diagnostics = do.call(rbind,results))
}
result <- measure()
stopifnot(length(result$available) == sum(support$retained))
saveRDS(result$available,file.path(out,"late_export_available.rds"))
readr::write_tsv(result$diagnostics,file.path(out,"lab_coverage.tsv"),num_threads = 1)
cat("Saved both adult releases and P12 and 5hmCG profiles.",
    sum(!result$available),"positions require joint exclusion in the new adult release.\n")
