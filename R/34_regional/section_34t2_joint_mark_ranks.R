# 34_regional/section_34t2_joint_mark_ranks.R
# Is high H3K36me2 level the same regional sign as increasing H3K36me2?
# Unit  a 25 kb bin, with library-specific percentiles and pilot DNA support
# Inputs  03b 1 kb tiles, 02 track labels, 34d, 34n2 pilots and 34r1 data
# Outputs  34_regional/tables/joint_mark_{ranks.rds,assignments.tsv.gz},
#          joint_marks_grid.tsv
# Working directory  research/R. Rscript 34_regional/section_34t2_joint_mark_ranks.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/joint_marks.R")
out <- "34_regional/tables"
raw <- readRDS(file.path(out,"multi25.rds"))[clean == TRUE]
tracks <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")
chromatin <- tracks[stage == "adult" & mark %in% c("ub","k36me2")]
fields <- paste0("adult_k36me2_",c("ctrl","mut"),"_main_4")
additional <- chromatin[track %in% fields]
print(additional[, .(track,role,note)])
stopifnot(nrow(additional) == 2L,all(additional$role == "sensitivity"))

# 34t2.1  Keep the uncertain pair separate from the five-pair estimate ---
# The filename for S8 and the normalized count matrix disagree about
# genotype. Use the count-matrix interpretation only in the sensitivity.
# Reconstruct both missing profiles directly from each set of 25 tiles.
extra <- matrix(NA_real_,nrow(raw),2L,dimnames = list(NULL,fields))
for (ch in unique(raw$chrom)) {
    tiles <- read_tiles(ch)
    rows <- which(raw$chrom == ch)
    first <- raw$start[rows] %/% 1000L + 1L
    stopifnot(all(tiles$start[first] == raw$start[rows]),all(tiles$end[first + 24L] == raw$end[rows]))
    values <- as.matrix(tiles[fields])
    total <- matrix(0,length(rows),2L)
    for (i in 0:24) total <- total + values[first + i, ]
    extra[rows, ] <- total / 25
    cat(ch,length(rows),"control and mutant measurements\n")
}
stopifnot(all(is.finite(extra)))
keep <- raw$ncg >= 10L
rank_groups <- function(label) {
    selected <- chromatin[mark == label & role == "primary"][order(condition,replicate)]
    ranks <- column_ranks(as.matrix(raw[,selected$track,with = FALSE]))
    list(ctrl = ranks[keep,selected$condition == "ctrl"],mut = ranks[keep,selected$condition == "mut"])
}
ub <- rank_groups("ub")
primary <- rank_groups("k36me2")
fourth <- column_ranks(extra)[keep, ]
six <- list(ctrl = cbind(primary$ctrl,fourth[,1]), mut = cbind(primary$mut,fourth[,2]))
for (group in c("ctrl","mut")) colnames(six[[group]])[6] <- fields[match(group,c("ctrl","mut"))]
stopifnot(ncol(ub$ctrl) == 6L,ncol(primary$ctrl) == 5L)
saveRDS(list(keys = raw[keep,..bed_keys],ranks = list(ub = ub,primary = primary,six = six),
             additional = additional,raw = extra),file.path(out,"joint_mark_ranks.rds"))

# 34t2.2  Cross both definitions of H3K36me2 with H2AK119ub change --------
# The primary track percentiles use all clean bins. Select the bins
# with ten common CpGs only after ranking. Some pilot endpoints have
# fewer measurements than the two primary CG outcomes.
d <- joint_inputs(out)$data
for (mark in c("ub","k36me2")) {
    x <- if (mark == "ub") ub else primary
    avg <- replicate_means(cbind(x$ctrl,x$mut))
    change <- replicate_means(x$mut) - replicate_means(x$ctrl)
    stopifnot(max(abs(avg - d[[paste0("adult_",mark,"_meanrank")]])) < 1e-8,
              max(abs(change - d[[paste0("adult_",mark,"_response")]])) < 1e-8)
}
groups <- d[, .(chrom,start,end, U = adult_ub_response,
    level = adult_k36me2_meanrank,shift = adult_k36me2_response,k_all,k_all_level)]
groups[, U_quintile := quantile_bins(U,5L,FALSE)]
groups[, level_quintile := quantile_bins(level,5L,FALSE)]
groups[, shift_quintile := quantile_bins(shift,5L,FALSE)]
print(table(level = groups$level_quintile,change = groups$shift_quintile))
write_precise(groups,file.path(out,"joint_mark_assignments.tsv.gz"))
cells <- list()
for (k in c(k36_level,k36_change)) {
    choice <- if (k == k36_level) groups$level_quintile else groups$shift_quintile
    for (outcome in joint_outcomes) {
        obs <- data.table(K_quintile = choice,U_quintile = groups$U_quintile,
                          level = groups$level,delta = groups$U,k_change = groups$shift,y = d[[outcome]])
        tab <- obs[is.finite(y), .(n = .N,K_level = mean(level),U_delta = mean(delta),K_delta = mean(k_change),
                   mean = mean(y),median = median(y),n_increasing = sum(y > 0),n_gain_1 = sum(y > 1),n_loss_1 = sum(y < -1)),
                   by = .(K_quintile,U_quintile)]
        cells[[paste(k,outcome)]] <- cbind(K_feature = k,outcome = outcome,tab)
    }
}
grid <- rbindlist(cells)
setorder(grid,K_feature,K_quintile,U_quintile,outcome)
print(grid[K_quintile == 5L & U_quintile == 5L])
write_precise(grid,file.path(out,"joint_marks_grid.tsv"))
cat("Saved per-library ranks, two classifications and the joint grid in",out,"\n")
