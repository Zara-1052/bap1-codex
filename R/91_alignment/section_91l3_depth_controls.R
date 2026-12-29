# 91_alignment/section_91l3_depth_controls.R
# Could changing depth alone produce the large change in broad peak count?
# Unit  sampled BEDPE row or paired BAM template in one adult MeCP2-GST control
# Inputs  91b individual mates, 91a registry, MACS2, awk and samtools
# Outputs  91_alignment/tables/recall/ with peak sets, draws and background estimates
# Working directory  research/R. Rscript 91_alignment/section_91l3_depth_controls.R

source("91_alignment/macs.R")
id <- "MeCP2adult_S1ctrl1"
bam <- fread("91_alignment/tables/alignments.tsv")[lib==id,path]
sam <- "/data2/codex/work/environments/mariner_env/bin/samtools"
mode <- "macs2broad"
phase <- Sys.getenv("AUDIT_MACS_DEPTH","all")
detector <- "awk"
draw_file <- file.path(peak_dir,"bedpe_draws.rds")
bed <- file.path(tempdir(),"selected.bedpe")
bam_sample <- file.path(tempdir(),"sampled.bam")
summary <- list()

# 91l3.1  Remove precisely the number excluded by MAPQ >=10 -----------------
# Sample F0 rows, including duplicate fragments. Preserve template order
# after sampling. The retained indices make each random choice inspectable.
if (phase %in% c("all","bedpe")) {
    records <- read_templates(id)
    n <- nrow(records)
    q10 <- sum(records$quality>=10L)
    rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(1L)
    selected <- sort(as.integer(reticulate::py_to_r(rng$choice(n,as.integer(q10),replace=FALSE)))+1L,
                     method="radix")
    stopifnot(length(selected)==q10,!anyDuplicated(selected))
    write_bedpe(records[selected],bed)
    summary$removal <- call_macs(bed,"aud_R10",mode)
    summary$repeat_draw <- call_macs(bed,"aud_R10_replay",mode)
    write_bedpe(records,bed)
    summary$repeat_all <- call_macs(bed,"aud_F0_replay",mode)

    # 91l3.2  Vary the retained fraction with the recorded awk RNG -----------
    # Reuse the same uniforms across fractions, just as resetting seed
    # 7 did in each version. Decide membership by the strict inequality in R.
    program <- sprintf('BEGIN{srand(7); for (i=0;i<%d;i++) printf "%%.17g\\n",rand()}',n)
    stream <- pipe(paste(detector,shQuote(program)),"r")
    uniform <- scan(stream,what=double(),quiet=TRUE)
    status <- close(stream)
    stopifnot(length(uniform)==n,all(uniform>=0 & uniform<1),!length(status) || status==0)
    probabilities <- c(aud_F0_frac0.97=.97,aud_F0_frac0.93=.93,aud_F0_sub7=.8965,
                       aud_F0_frac0.85=.85,aud_F0_frac0.80=.80)
    assignments <- lapply(probabilities,function(q) packBits(c(uniform<q,rep(FALSE,(-n)%%8L))))
    saveRDS(list(universe=n,exact_n=selected,probabilities=probabilities,packed=assignments),draw_file)
    for (tag in names(probabilities)) {
        keep <- which(uniform<probabilities[tag])
        write_bedpe(records[keep],bed)
        summary[[tag]] <- call_macs(bed,tag,mode)
        stopifnot(summary[[tag]]$fragments==length(keep))
    }
}

# 91l3.3  Ask the same question using the full BAM --------------------------
# Samtools' stable name-based sampler preserves both mates. This universe
# includes other contigs and differs from the chromosome-restricted BEDPE.
# The historical first R85 attempt mistakenly requested another 90%
# sample and was halted before the peak caller. The identical seed-7
# 90% request is already present as its own analysis.
if (phase %in% c("all","bam")) {
    plan <- data.table(tag=c("S1_F0","S1_R90s7","S1_R90s11","S1_R85s7"),
                       seed=c(NA,7L,11L,7L),percent=c(100L,90L,90L,85L))
    for (i in seq_len(nrow(plan))) {
        job <- plan[i]
        path <- bam
        if (job$percent<100L) {
            selection <- sprintf("%d.%02d",job$seed,job$percent)
            args <- c("view","-b","-s",selection,"-o",bam_sample,bam)
            cat(sam,paste(args,collapse=" "),"\n")
            stopifnot(system2(sam,shQuote(args))==0L,system2(sam,c("quickcheck",shQuote(bam_sample)))==0L)
            path <- bam_sample
        }
        summary[[job$tag]] <- call_macs(path,job$tag,mode,"BAMPE")
    }
}
measurements <- rbindlist(summary)
print(measurements[,.(tag,fragments,d,lambda_bg,peaks,bp,weak_q)])
write_precise(measurements,file.path(peak_dir,paste0("depth_",phase,".tsv")))
cat("Saved",nrow(measurements),"MACS2 depth controls under",peak_dir,"\n")
