# 29_dna_counts/section_29dn02_dyad_selection.R
# Which previously shared CpGs change or disappear in the new adult release?
# Unit    one mm10 CpG with its old fractions and new measurements in eight adult pools
# Inputs  29dn01 fixed windows, 01b old calls and 01c aligned adult counts
# Outputs per-chromosome positions, overlap index, inclusion flags and altered observations
# From research/R in mariner_env run
# Rscript 29_dna_counts/section_29dn02_dyad_selection.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_dna_counts/tables"
source("29_dna_counts/dyad_measurements.R")
samples <- fread(file.path(out,"pools.tsv"))
windows <- fread(file.path(out,"windows.tsv.gz"))
grid <- fread("01_measurements/tables/aligned.tsv")
dest <- file.path(out,"membership")
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
rounding <- .000501
adult <- which(samples$stage=="adult")

# 29dn02.1  How often does a CpG contribute to different windows? ----
# An occurrence has a region ID and a CpG ID. A covered position
# contributes once to each overlapping interval. Inspect one region
# before repeating the construction on all chromosomes.
example <- windows[landmark==windows$landmark[1L]]
example_sites <- read_sites(example$chrom[1L])
membership <- dyad_membership(example_sites,example)
used <- membership$index[membership$site]
print(cbind(example[membership$region[1:8],.(landmark,region,side,start,end)],
            position=example_sites$pos[used[1:8]]))

# 29dn02.2  Restrict the new export to the earlier common support ----
# The typed counts can sum to less than the total modified count.
# A missing usable depth in one adult pool removes the CpG for
# all 16 pools. Mark depth decisions on the adult pools alone.
select_sites <- function(chr) {
  sites <- read_sites(chr)
  regions <- windows[chrom==chr]
  previous <- sites$common
  counts <- read_counts("adult",chr)
  stopifnot(identical(dimnames(sites$milli)[[2L]],samples$sample_id),
    identical(dimnames(counts)[[2L]],samples$sample_id[adult]),
    identical(dimnames(counts)[[3L]],fields),nrow(counts)==length(sites$pos),
    min(counts)>=0L,all(diff(sites$pos)>0))
  depth <- counts[,,"num_modC"]+counts[,,"num_C"]
  observed <- rowSums(depth>0L)==length(adult)
  stopifnot(sum(previous)==grid[chrom==chr,old_all],
       sum(observed)==grid[chrom==chr,adult_new],
       sum(previous & !observed)==grid[chrom==chr,absent_adult_new],
       all(counts[,,"num_modC"]>=counts[,,"num_mC"]+counts[,,"num_hmC"]),
       all(counts[,,"num_total"]>=depth))
  membership <- dyad_membership(sites,regions)
  index <- membership$index
  eligible <- observed[index]
  new_depth <- depth[index,,drop=FALSE]
  low <- do.call(pmin,as.data.frame(new_depth))
  high <- do.call(pmax,as.data.frame(new_depth))
  old_m <- sites$milli[index,adult,"mc"]/1000
  old_h <- sites$milli[index,adult,"hmc"]/1000
  # Use one as a temporary denominator only for excluded sites.
  # They are never marked as a mismatch or used for new estimates.
  safe <- new_depth
  safe[!eligible,] <- 1
  dm <- counts[index,,"num_mC"]/safe-old_m
  dh <- counts[index,,"num_hmC"]/safe-old_h
  disagree <- (abs(dm)>rounding | abs(dh)>rounding) & eligible
  mismatch <- rowSums(disagree)>0L
  frequency <- tabulate(membership$site,nbins=length(index))
  dyads <- data.table(grid_row=index,pos=sites$pos[index],occurrences=frequency,
       observed=eligible,mismatch=mismatch,depth_min=low,depth_max=high,depth_mean=rowMeans(new_depth))
  dyads[,c("legacy","legacy_kept","equal","pooled"):=list(TRUE,observed,observed,observed)]
  dyads[,mean10:=observed & depth_mean>=10]
  dyads[,each5:=observed & depth_min>=5L]
  dyads[,each5_80:=each5 & depth_max<=80L]
  stopifnot(all(dyads$occurrences>=1L))
  saveRDS(list(dyads=dyads,region=membership$region,site=membership$site,
          windows=regions$index),file.path(dest,paste0(chr,".rds")))

  # 29dn02.3  Preserve the first point of disagreement ----
  # Keep differences on the fraction scale, new minus previous.
  # A CpG absent from the new release can be outside all study windows.
  pair <- which(disagree,arr.ind=TRUE)
  mismatches <- data.table(chrom=chr,position=dyads$pos[pair[,1]],sample=samples$sample_id[adult[pair[,2]]],
       old_mc=old_m[pair],old_hmc=old_h[pair],new_mc=(counts[index,,"num_mC"]/safe)[pair],
       new_hmc=(counts[index,,"num_hmC"]/safe)[pair],depth=new_depth[pair],occurrences=frequency[pair[,1]])
  lost <- which(previous & !observed)
  missing <- data.table(chrom=rep(chr,length(lost)),position=sites$pos[lost],in_windows=lost %in% index,
                        n_empty=rowSums(depth[lost,,drop=FALSE]==0L))
  summary <- data.table(chrom=chr,n_positions=sum(previous),n_uncovered=length(lost),
       n_intervals=nrow(regions),covered_by_windows=nrow(dyads),lost_distinct=sum(!eligible),
       lost_occurrences=sum(frequency[!eligible]),mismatch_distinct=sum(mismatch),
       mismatch_occurrences=sum(frequency[mismatch]))
  print(summary)
  list(summary=summary,lost=missing,changed=mismatches)
}
checks <- parallel::mclapply(grid$chrom,select_sites,mc.cores=workers)
bad <- which(!vapply(checks,is.list,TRUE))
if (length(bad)) stop(grid$chrom[bad[1]]," ",checks[[bad[1]]])
summary <- rbindlist(lapply(checks,"[[","summary"))
lost <- rbindlist(lapply(checks,"[[","lost"))
changed <- rbindlist(lapply(checks,"[[","changed"))
print(summary[,lapply(.SD,sum),.SDcols=names(summary)[-1]])
print(lost[in_windows==TRUE])
print(changed[,.(changed=.N),by=sample])
write_precise(summary,file.path(out,"coverage.tsv"))
write_precise(lost,file.path(out,"uncovered.tsv"))
write_precise(changed,file.path(out,"changed_fractions.tsv.gz"))
cat("Saved dyad-level assignments and release discrepancies in",out,"\n")
