# 39_trans/section_39t6_segment_resampling.R
# How variable is the mark ratio when genomic regions are omitted or resampled?
# Unit  a 20 Mb segment, a chromosome or one matched genomic resample
# Inputs  39t5 block contributions and 39t1 one-based segment assignments
# Outputs  39_trans/tables/saddle/{resampled.tsv,omissions.tsv.gz,draws.rds,
#          paired_scores.tsv.gz,score_effects.tsv}
# Working directory  research/R. Rscript 39_trans/section_39t6_segment_resampling.R

source("39_trans/saddle_inputs.R")
source("39_trans/saddle_scores.R")
np <- reticulate::import("numpy",convert=FALSE)
joint_draws <- 1000L
# The separate short-range launch command is missing. At the recorded
# seed, 300 draws recover the first recorded adult summary. All other
# short-range marks and P13 are independent checks of this inference.
short_draws <- 300L
data <- readRDS(file.path(folder,"bins.rds"))
segments <- unique(data$positions[autosome==TRUE,.(segment,chrom)])
setorder(segments,segment)
n <- nrow(segments)
chromosomes <- unique(segments$chrom)
stopifnot(identical(segments$segment,seq_len(n)),length(chromosomes)==19L)

# 39t6.1  Use the same omitted positions in both genotypes ----------------
remove_segment <- 1-diag(n)
remove_chromosome <- outer(chromosomes,segments$chrom,"!=")*1
fixed <- rbind(rep(1,n),remove_segment,remove_chromosome)
index <- data.table(unit=c("all",rep("segment",n),rep("chromosome",length(chromosomes))),
               excluded=c("none",as.character(segments$segment),chromosomes))
jackknife <- function(d) sqrt((length(d)-1)/length(d)*sum((d-mean(d))^2))

# 39t6.2  Preserve the generator, size, order and pairing of the bootstrap -
# Each new settings file starts at seed 12345. Long cis and trans were
# generated together. Short cis was generated separately. Every draw uses
# n segment indices with replacement, in the genomic order of the Cooler.
draw_set <- function(regimes,width,stage,ctrl,mut,draws) {
    rng <- np$random$default_rng(12345L)
    summaries <- selections <- omitted <- boot <- list()
    for (mark in marks) for (regime in regimes) for (partition in c("fixedctrl","own")) {
        key <- paste(mark,regime,partition,width,sep="_")
        sample <- array_from_file(rng$integers(0L,n,size=reticulate::tuple(draws,n)))
        weights <- t(apply(sample+1L,1L,tabulate,nbins=n))
        stopifnot(all(rowSums(weights)==n))
        values <- rbind(fixed,weights)
        wt <- weight_scores(ctrl[[key]],values)
        ko <- weight_scores(mut[[key]],values)
        ratio <- log2(ko/wt)
        first <- seq_len(nrow(fixed))
        resampled <- tail(ratio,draws)
        point <- ratio[1L]
        out <- cbind(index,wt=wt[first],ko=ko[first],change=ratio[first])
        row <- data.table(timepoint=stage,mark,regime,partition,width)
        summary <- data.table(score_ctrl=wt[1L],score_mut=ko[1L],log2_mut_over_ctrl=point,
                 jk_seg_se=jackknife(out[unit=="segment",change]),
                 jk_chrom_se=jackknife(out[unit=="chromosome",change]),
                 boot_med=median(resampled),boot_lo=quantile(resampled,.025,names=FALSE),
                 boot_hi=quantile(resampled,.975,names=FALSE))
        summaries[[key]] <- cbind(row,summary)
        omitted[[key]] <- cbind(row,out)
        boot[[key]] <- cbind(row,draw=seq_len(draws),ctrl=tail(wt,draws),mut=tail(ko,draws),change=resampled)
        selections[[key]] <- sample
    }
    list(summary=rbindlist(summaries),omissions=rbindlist(omitted),draws=selections,boot=rbindlist(boot))
}
sets <- list()
for (stage in c("adult","P13")) {
    ctrl <- readRDS(file.path(folder,paste0(stage,"_ctrl_blocks.rds")))
    mut <- readRDS(file.path(folder,paste0(stage,"_mut_blocks.rds")))
    for (width in c(4L,8L)) {
        for (group in c("joint","short")) {
            bands <- if (group=="joint") c("trans","longcis") else "shortcis"
            key <- paste(stage,width,group,sep="_")
            n_draws <- if (group=="joint") joint_draws else short_draws
            sets[[key]] <- draw_set(bands,width,stage,ctrl,mut,n_draws)
            cat(key,"paired bootstrap complete\n")
        }
    }
}
summary <- rbindlist(lapply(sets,"[[","summary"))
print(summary[width==4L & partition=="fixedctrl",.(timepoint,mark,regime,log2_mut_over_ctrl,jk_seg_se,boot_lo,boot_hi)])
write_precise(summary,file.path(folder,"resampled.tsv"))
write_precise(rbindlist(lapply(sets,"[[","omissions")),file.path(folder,"omissions.tsv.gz"))
write_precise(rbindlist(lapply(sets,"[[","boot")),file.path(folder,"paired_scores.tsv.gz"))
saveRDS(list(segments=segments,draws=lapply(sets,"[[","draws")),file.path(folder,"draws.rds"))

# 39t6.3  Contrast the two components before evaluating the net change ---
full <- rbindlist(lapply(samples$id,function(name) fread(file.path(folder,paste0(name,"_scores.tsv")))))
wide <- dcast(full,timepoint+mark+partition+regime+mask+width~cond,value.var=c("high","cross","score"))
wide[, `:=`(high_high=log2(high_mut/high_ctrl),off_corner=log2(cross_mut/cross_ctrl),
              net_score=log2(score_mut/score_ctrl))]
stopifnot(max(abs(wide$high_high-wide$off_corner-wide$net_score))<1e-12)
print(wide[width==4L & partition=="fixedctrl" & regime=="trans",
            .(timepoint,mark,mask,high_high,off_corner,net_score)])
write_precise(wide,file.path(folder,"score_effects.tsv"))
cat("Saved all window and region effects in",folder,"\n")
