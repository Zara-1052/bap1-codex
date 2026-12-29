# 21_variant/section_21j_k36.R
# How sensitive is the prediction to H3K36me3 and including H3K36me2 pair 4?
# Unit: paired fixed windows from 21h, with all chromosome holdouts.
# Inputs: 02a track registrations, 03b tiles, 21d draws, 21h model rows.
# Outputs: tables/histone_sensitivity.tsv.gz, k36_changes.tsv.gz.
# Working directory: research/R
# Rscript 21_variant/section_21j_k36.R

library(data.table)
setDTthreads(1L)
source("shared/measurements.R")
source("21_variant/arm_measurements.R")
source("21_variant/arm_effects.R")
source("21_variant/oriented_effects.R")
source("21_variant/arm_balance.R")
source("21_variant/grid_windows.R")
source("21_variant/grid_models.R")
arm_dir <- Sys.getenv("BAP1_ARM_DIR",file.path(Sys.getenv("TMPDIR",tempdir()), "bap1_arms"))
out <- "21_variant/tables"
draws <- as.matrix(fread(file.path(out,"chromosome_draws.tsv.gz")))
widths <- c(4L,8L,25L,100L,400L)
k36 <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")[stage=="adult" & mark=="k36me2"]
setorder(k36,condition,replicate)
print(k36[, .(track,condition,replicate,role)])
stopifnot(nrow(k36)==12L,all(table(k36$condition,k36$replicate)==1L))

# 21j.1  Recover all six pairs without redefining windows ----
# Group A uses replicates 1–3, group B uses 4–6. Hold all other assays and
# DNA measurements unchanged. Count the original 1 kb bins at full weight.
six_pair_arms <- function(chr) {
  tiles <- read_tiles(chr)
  signals <- as.matrix(tiles[,k36$track,drop=FALSE])
  rows <- lapply(widths,function(w) {
    total <- nrow(tiles) %/% (2L*w)
    arms <- aggregate_arms(signals,w,total)/w
    left <- seq.int(1L,nrow(arms),by=2L)
    right <- left+1L
    result <- data.table(chrom=chr,start=(seq_len(total)-1L)*w*2000L,arm_kb=w)
    for (split in c("A","B")) {
      include <- k36$replicate %in% (if (split=="A") 1:3 else 4:6)
      ctrl <- log2(rowMeans(arms[,include & k36$condition=="ctrl",drop=FALSE])+.25)
      mut <- log2(rowMeans(arms[,include & k36$condition=="mut",drop=FALSE])+.25)
      effect <- mut-ctrl
      key <- paste0("k36me2_",split)
      result[, (key) := single_precision(effect[right] - effect[left])]
      result[, (paste0(key,"ctrl")) := single_precision(ctrl[right] - ctrl[left])]
      result[, (paste0(key,"ctrlmean")) := single_precision((ctrl[right] + ctrl[left])/2)]
    }
    result
  })
  rbindlist(rows)
}
full <- rbindlist(lapply(chromosomes_mm10,six_pair_arms))
keys <- c("chrom","start","arm_kb")
stopifnot(!anyDuplicated(full,by=keys))

# 21j.2  Compare the same held-out pairs under four assay definitions ----
# Omit H3K36me3 as a sensitivity to the antibody issue. The two changes
# are independent. The primary re-fit is a within-script control.
cases <- data.table(case=c("primary","omit_K36me3","six_pairs","both"),
                    use_all=c(FALSE,FALSE,TRUE,TRUE),omit=c(FALSE,TRUE,FALSE,TRUE))
partitions <- CJ(chip=c("A","B"),dna=c("A","B"))
results <- list()
for (w in widths) {
  d <- read_grid(arm_dir,w)
  d <- d[share_ok == 1]
  extra <- character()
  if (w >= 25L) {
    d <- d[pc_complete == 1]
    extra <- regional_terms
  }
  setDT(d)
  matched <- full[d,on=keys,which=TRUE]
  stopifnot(!anyNA(matched),length(matched)==nrow(d),!anyDuplicated(matched))
  expanded <- copy(d)
  for (name in setdiff(names(full),keys)) set(expanded,j=name,value=full[[name]][matched])
  for (j in seq_len(nrow(cases))) {
    data <- if (cases$use_all[j]) expanded else d
    families <- if (cases$omit[j]) setdiff(family_names,"k36me3") else family_names
    for (i in seq_len(nrow(partitions))) {
      labels <- data.table(case=cases$case[j],arm_kb=w,chip=partitions$chip[i],dna=partitions$dna[i],
                           model=ifelse(w>=25L,"regional","adjusted"))
      design <- grid_design(data,labels$chip,labels$dna,extra,TRUE,families)
      fit <- chromosome_predictions(design)
      results[[paste(w,j,i)]] <- cbind(labels,summarize_predictions(fit,nrow(data),draws))
      rm(design)
    }
  }
  cat(format(Sys.time()),w,"kb",nrow(d),"pairs\n")
  rm(d,expanded,data)
  gc()
}
sensitivity <- rbindlist(results)
fwrite(sensitivity,file.path(out,"histone_sensitivity.tsv.gz"),sep="\t")

# 21j.3  Focus on the H2AK119ub increment in held-out predictive accuracy ----
increments <- sensitivity[mark=="ub",.(mean_last=mean(last),smallest=min(last),largest=max(last)),
                          by=.(arm_kb,case,target)]
baseline <- increments[case=="primary",.(arm_kb,target,primary=mean_last)]
comparison <- merge(increments,baseline,by=c("arm_kb","target"))
comparison[, shift := mean_last - primary]
print(comparison[arm_kb==25L])
fwrite(comparison,file.path(out,"k36_changes.tsv.gz"),sep="\t")
cat("Saved four H3K36 definitions and changes in",out,"\n")
