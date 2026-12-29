# 21_variant/section_21h_grid.R
# Do arm differences persist away from preselected regulatory centers?
# Unit: a pair of adjacent, disjoint, genome-fixed windows on one autosome.
# Inputs: 01b sites, 03b 1 kb tiles and adult PC1, 25 kb RNA counts,
# DPA track assignments, FASTA, deletion and artifact masks.
# Outputs: tables/grid_n.tsv, grid/ eligibility and count checks by chromosome,
# and per-width model inputs under BAP1_ARM_DIR/grid (large, EC2).
# Working directory: research/R
# Rscript 21_variant/section_21h_grid.R

library(data.table)
setDTthreads(1L)
source("shared/measurements.R")
source("21_variant/arm_measurements.R")
source("21_variant/arm_effects.R")
source("21_variant/grid_windows.R")
out <- "21_variant/tables"
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
arm_dir <- Sys.getenv("BAP1_ARM_DIR", file.path(Sys.getenv("TMPDIR", tempdir()), "bap1_arms"))
rna_dir <- Sys.getenv("BAP1_RNA_25KB","34_regional/tables")
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
fasta <- file.path(work,"reference_data/mm10.fa")
mm10 <- fread(paste0(fasta,".fai"),header=FALSE)
dir.create(file.path(arm_dir,"grid"),recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,"grid"),recursive=TRUE,showWarnings=FALSE)
current <- fread(file.path(out,"splits.tsv"))
old <- fread(file.path(out,"historical/splits.tsv"))
early <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")[stage == "P12" & role == "primary" &
                                                                  mark %in% c("ac","ub","me3")]
pools <- readRDS("01_measurements/tables/library_qc.rds")
rna <- fread(file.path(rna_dir,"rna_bin_counts.tsv.gz"))
library_sizes <- fread(file.path(rna_dir,"rna_bin_libraries.tsv"))
pc <- fread("03_regions/tables/adult_pc1.tsv.gz")
blacklist_files <- file.path(repos,"mariner_hi-c",c("tads/cre_artifact_blacklist.bed",
                                                   "abc/reference/mm10_merged_blacklist.bed"))
blacklist <- rbindlist(lapply(blacklist_files,fread,header=FALSE,select=1:3,col.names=c("chrom","start","end")))
chromosomes <- chromosomes_mm10
focus <- Sys.getenv("BAP1_GRID_CHROM")
if (nzchar(focus)) chromosomes <- strsplit(focus,",",fixed=TRUE)[[1L]]

# 21h.1  Start with complete 1 kb bins ----
# The final partial bin never defines an arm. Require both sides free of
# Ns and blacklists. Keep individual tiles with no common CpGs as zero
# contributions to both the sum and denominator until aggregation.
load_chromosome <- function(chr) {
  n <- mm10[V1 == chr,V2] %/% 1000L
  table <- read_tiles(chr)[seq_len(n), ]
  stopifnot(all(table$chrom == chr),all(table$start == (seq_len(n)-1L)*1000L),
            all(table$end == table$start + 1000L))
  region <- GenomicRanges::GRanges(chr,IRanges::IRanges(1L,n*1000L))
  sequence <- Rsamtools::scanFa(fasta,param=region)[[1L]]
  bases <- sequence_composition(sequence,table$start,table$end)
  masks <- blacklist[chrom == chr]
  bad <- bases$ns > 0
  if (nrow(masks)) bad <- bad | overlaps_bed(table,masks)
  labels <- as.vector(t(outer(pools$sample_id,c("mc","hmc"),paste,sep="_")))
  dna <- as.matrix(table[,labels,drop=FALSE])
  stopifnot(all(is.na(dna[table$ncg==0,,drop=FALSE])), all(is.finite(dna[table$ncg>0,,drop=FALSE])))
  dna[table$ncg==0,] <- 0
  signal <- as.matrix(table[,c(current$track,early$track),drop=FALSE])
  stopifnot(all(is.finite(signal)))
  list(n=n, counts=cbind(nref=table$nref,ncg=table$ncg),
       dna_sum=dna * table$ncg, signal=signal, gc=bases$gc, bad=bad)
}

# 21h.2  Check four intervals per width directly at the measurement scale ----
# Reproduce the PCG64 selections. Recompute a 50 bp signal integral and
# every pool's average over individual complete CpGs in the arm.
check_arms <- function(arms, starts, width_bp, signal, sites, rng) {
  index <- as.integer(reticulate::py_to_r(rng$choice(as.integer(nrow(arms)),size=4L,replace=FALSE)))+1L
  actual <- signal_mean(signal,starts[index],starts[index]+width_bp)
  target <- arms$adult_ub_ctrl_all_1[index]
  stopifnot(all(abs(actual-target) <= 1e-5 + 1e-5 * abs(target)))
  pos <- sites$pos[sites$common]
  bounds <- site_bounds(pos,starts[index],starts[index]+width_bp)
  stopifnot(all(bounds$n == arms$ncg[index]))
  site_rows <- which(sites$common)
  errors <- vapply(seq_along(index), function(j) {
    selected <- site_rows[(bounds$left[j]+1L):bounds$right[j]]
    individual <- float32(sites$milli[selected,,,drop=FALSE]/1000)
    measured <- apply(individual,c(2L,3L),mean) * 100
    labels <- as.vector(outer(pools$sample_id,c("mc","hmc"),paste,sep="_"))
    observed <- as.numeric(arms[index[j], ..labels])
    max(abs(as.numeric(measured)-observed))
  },numeric(1))
  stopifnot(all(errors <= .0001))
  data.table(start=starts[index],width_bp, ncg=bounds$n,signal_error=abs(actual-target),max_cg_error=errors)
}

# 21h.3  Pair consecutive arms at each width ----
# The same regulatory neighborhood can contribute to several scales.
# Within a scale every base is used at most once. Use a separate flag
# for 5hmCG share because tiny total-modification denominators are unstable.
for (chr in chromosomes) {
  cat(format(Sys.time()),chr,"reading tiles from 03b\n")
  input <- load_chromosome(chr)
  broad <- broad_inputs(chr,input$n%/%25L,rna,library_sizes,pc)
  sites <- read_sites(chr)
  signal <- read_track(chr,"adult_ub_ctrl_all_1",bins)
  rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(4033L+as.integer(sub("chr","",chr)))
  eligibility <- checks <- counts <- list()
  for (w in grid_widths) {
    total <- input$n %/% (2L*w)
    pair_starts <- (seq_len(total)-1L) * 2000L * w
    l <- 2L * seq_len(total) - 1L
    r <- l + 1L
    arm_counts <- aggregate_arms(input$counts,w,total)
    arm_clean <- as.vector(aggregate_arms(input$bad,w,total)) == 0
    clean <- arm_clean[l] & arm_clean[r]
    eligible <- clean & pmin(arm_counts[l,"ncg"],arm_counts[r,"ncg"]) >= 3
    if (sum(eligible) < 2L) stop("Insufficient pairs at ",chr," ",w," kb")
    take <- rep(eligible,each=2L)
    starts <- (which(take)-1L) * w * 1000L
    # Each CpG contributes once in a DNA average. Equal-width signal
    # tiles contribute equally to the mean even if CpGs are absent.
    dna <- aggregate_arms(input$dna_sum,w,total)[take,,drop=FALSE] * 100 / arm_counts[take,"ncg"]
    chromatin <- aggregate_arms(input$signal,w,total)[take,,drop=FALSE] / w
    gc <- as.vector(aggregate_arms(input$gc,w,total))[take] / w
    arms <- cbind(data.table(gc=gc),as.data.table(arm_counts[take,,drop=FALSE]),
                  as.data.table(dna),as.data.table(chromatin))
    checks[[as.character(w)]] <- check_arms(arms,starts,w*1000L,signal,sites,rng)
    left <- arms[seq.int(1L,.N,by=2L)]
    right <- arms[seq.int(2L,.N,by=2L)]
    fields <- c(arm_effects(left,right,pools,current,early,old), adult_share(left,right,pools))
    # RNA and PC1 are reported in 25 kb windows, so add them only where
    # each arm contains an integral number of those windows.
    if (w >= 25L) fields <- c(fields,broad_responses(broad,w,total,eligible))
    frame <- as.data.table(lapply(fields,single_precision))
    frame[, c("arm_kb","chrom","start","end") := list(w,chr,pair_starts[eligible],pair_starts[eligible]+w*2000L)]
    stopifnot(all(frame$start == starts[seq.int(1L,length(starts),2L)]),
              all(frame$end == starts[seq.int(2L,length(starts),2L)] + 1000L*w))
    saveRDS(frame,grid_file(arm_dir,chr,w),compress="gzip")
    counts[[as.character(w)]] <- data.table(chrom=chr,arm_kb=w,total=total,clean=sum(clean),
      eligible=sum(eligible),share_ok=sum(frame$share_ok),pc_complete=if(w>=25L) sum(frame$pc_complete) else 0)
    eligibility[[as.character(w)]] <- data.table(start=pair_starts,arm_kb=w,clean,eligible,
                                                 left_n=arm_counts[l,"ncg"],right_n=arm_counts[r,"ncg"])
    rm(arms,left,right,dna,chromatin,fields,frame)
  }
  print(rbindlist(counts))
  for (item in c("checks","counts","eligibility")) {
    record <- switch(item,checks=checks,counts=counts,eligibility=eligibility)
    fwrite(rbindlist(record),file.path(out,"grid",paste0(chr,"_",item,".tsv.gz")),sep="\t")
  }
  rm(sites,signal,input)
  gc(verbose=FALSE)
}
if (!nzchar(focus)) {
  combined <- rbindlist(lapply(file.path(out,"grid",paste0(chromosomes_mm10,"_counts.tsv.gz")),fread))
  fwrite(combined,file.path(out,"grid_n.tsv"),sep="\t")
  print(combined[, .(eligible=sum(eligible),share_ok=sum(share_ok)),by=arm_kb])
}
cat("Saved fixed-grid membership checks in",file.path(out,"grid"),"\n")
