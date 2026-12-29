# 29_shipman/section_29sh14_adjacent_controls.R
# Does input recovery distinguish the selected center more strongly than its neighbors?
# Unit    one 10 kb central bin and the mean of up to ten valid neighboring bins
# Inputs  29sh03, 29sh04 and 29sh10 IP and input profiles plus 29sh13 unrelated inputs
# Outputs paired center and neighbor ratios, flank eligibility, fixed assignments and the failed earlier arithmetic
# From research/R in mariner_env run
# Rscript 29_shipman/section_29sh14_adjacent_controls.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_shipman/tables"
source("29_shipman/input_profiles.R")
profiles <- readRDS(file.path(out,"deposited.rds"))
counts <- readRDS(file.path(out,"sampled.rds"))
selectors_used <- fread(file.path(out,"selectors.tsv"))[condition=="QuiKO"]
filters <- c("mq3","mq30","dedup")
source("29_shipman/nearby_recovery.R")
source("29_shipman/recovery_groups.R")
brain <- readRDS(file.path(out,"brain_inputs.rds"))
grid <- profiles$grid
choose <- selectors_used[region=="intergenic"]
history <- file.path(out,"historical")
dir.create(history,showWarnings=FALSE)
rows <- which(grid$valid & grid$intergenic_far)
all <- seq_len(nrow(grid))
quintuple <- cell_profiles(profiles,all,"QuiKO")
parental <- cell_profiles(profiles,all,"Parental")
measurements <- list(unrelated_input=brain,QuiKO_H3K27me3=quintuple$H3K27me3,
       QuiKO_H3K36me3=quintuple$H3K36me3,Parental_H3K36me3=parental$H3K36me3,
       mq3_input=sampled_counts(counts,all,"input","mq3"),
       mq3_H3K36me3=sampled_counts(counts,all,"H3K36me3","mq3"))

# 29sh14.1  Keep the original failed precision check visible ----
# Every 10 kb center can use the five neighboring bins on each side
# within chromosome. Require six valid neighbors and exclude the center.
# The first implementation subtracted single-precision running totals.
# Compare with direct sums at its three diagnostic bins per chromosome.
early <- nearby_signal(brain,grid,single=TRUE)
failure <- early$checks[pass==FALSE][1L]
print(failure)
print(early$checks[chrom==failure$chrom & center0==failure$center0])
write_precise(early$checks,file.path(history,"neighbor_checks.tsv"))
saveRDS(early$mean,file.path(history,"earlier_neighbors.rds"))

# 29sh14.2  Use full precision for the cumulative sums on both sides ----
# The other ChIP and CUT&RUN columns were promoted before accumulation
# in both releases. Only the unrelated input matrix used float32.
flank <- lapply(measurements,nearby_signal,grid=grid,single=FALSE)
proof <- rbindlist(lapply(flank,"[[","checks"),idcol="assay")
stopifnot(all(proof$pass))
write_precise(proof,file.path(out,"neighbor_checks.tsv"))
center <- lapply(measurements,function(x)x[rows,,drop=FALSE])
neighbors <- lapply(flank,function(x)x$mean[rows,,drop=FALSE])
support <- rowSums(!is.finite(do.call(cbind,neighbors)))==0L
comparison <- cbind(grid[rows,.(row0,chrom,start,end)],available=flank[[1L]]$support[rows],support)
stopifnot(all(comparison$support==(comparison$available>=6L)))
print(comparison[,.N,by=support])
write_precise(comparison,file.path(out,"neighbor_support.tsv.gz"))
saveRDS(neighbors,file.path(out,"neighbors.rds"))

# 29sh14.3  Measure the center and flank on identical eligible windows ----
# Refit the same GC, CpG and alternate-mark strata after this support
# restriction. The non-test CUT&RUN libraries and unrelated inputs are
# measured separately. A higher center ratio than flank ratio points
# to a local component of recovery rather than a broad regional level.
contrasts <- diagnostic <- list()
for (i in seq_len(nrow(choose))) {
  choice <- choose[i]
  id <- with(choice,choice_id(region,condition,selector,rep))
  plan <- readRDS(file.path(out,"matches",paste0(id,".rds")))
  stopifnot(all(plan$row0==rows-1L))
  match <- recovery_weights(plan,support)
  saveRDS(match,file.path(out,paste0("flank_weights_",choice$selector,"_",choice$rep,".rds")))
  chrom <- grid$chrom[rows]
  for (kind in names(neighbors)) {
    mid <- center[[kind]]
    side <- neighbors[[kind]]
    # Only rows with zero final mass represent unsupported flanks.
    side[!support,] <- 0
    z <- profile_ratios(chrom,match,mid)$log2_ratio
    y <- profile_ratios(chrom,match,side)$log2_ratio
    result <- data.table(selector=choice$selector,rep=choice$rep,assay=kind,number=seq_along(z),
         n_high=sum(match$high>0),n_low=sum(match$low>0),center=z,neighbor=y,delta=z-y)
    contrasts[[paste(id,kind)]] <- result
    if (kind=="unrelated_input") {
      # This is a sensitivity after the historical stop.
      prior <- early$mean[rows,,drop=FALSE]
      prior[!support,] <- 0
      estimate <- profile_ratios(chrom,match,prior)$log2_ratio
      diagnostic[[id]] <- cbind(result,earlier=estimate,shift=y-estimate,
                    sign_change=sign(z-y)!=sign(z-estimate))
    }
  }
}
summary <- rbindlist(contrasts)
changes <- rbindlist(diagnostic)
print(summary[selector=="H3K27me3",.(center=mean(center),flank=mean(neighbor),delta=mean(delta)),by=.(rep,assay)])
print(changes[,.(rows=.N,max_change=max(abs(shift)),direction=sum(sign_change))])
write_precise(summary,file.path(out,"shipman_recovery_flanks.tsv"))
write_precise(changes,file.path(history,"neighbor_consequences.tsv"))
cat("Saved all central and neighboring spatial contrasts in",out,"\n")
