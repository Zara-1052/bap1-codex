# 39_trans/section_39t7_saddle_versions.R
# Which part of the score changes when the label mask or averaging unit changes?
# Unit  one ratio of mean contacts over pixels or over equally weighted rank cells
# Inputs  39t5 rank matrices, 39t6 direct and resampled estimates
# Outputs  39_trans/tables/saddle/{review_effects.tsv,figure4.tsv,
#          decomposition.tsv,display_cells.tsv.gz}
# Working directory  research/R. Rscript 39_trans/section_39t7_saddle_versions.R

source("39_trans/saddle_inputs.R")
measurements <- fread(file.path(folder,"score_effects.tsv"))
resampled <- fread(file.path(folder,"resampled.tsv"))
keys <- c("timepoint","mark","regime","partition","width")

# 39t7.1  Recreate the historical comparison between the two masks -------
# The primary difference is the extra 529 artifact labels removed after
# ranking. Both scores use the same raw maps and chromosome expectations.
lab <- measurements[mask=="lab"]
review <- measurements[mask=="review" & regime!="longcis_unsmoothed"]
original <- review[,.(timepoint,mark,regime,partition,width,
             replay_score_ctrl=score_ctrl,replay_score_mut=score_mut,replay_log2=net_score)]
masked <- resampled[,.(timepoint,mark,regime,partition,width,lab_score_ctrl=score_ctrl,
             lab_score_mut=score_mut,lab_log2=log2_mut_over_ctrl,lab_jk_seg_se=jk_seg_se)]
compared <- merge(original,masked,by=keys)
compared[, `:=`(corner=ifelse(width==4L,"10%","20%"),diff_log2=replay_log2-lab_log2,
                 rel_diff_ctrl=replay_score_ctrl/lab_score_ctrl-1,
                 rel_diff_mut=replay_score_mut/lab_score_mut-1,
                 sign_change=sign(replay_log2)!=sign(lab_log2))]
print(compared[,.(n=.N,largest=max(abs(diff_log2)),sign_changes=sum(sign_change)),by=.(timepoint,regime,corner)])
write_precise(compared,file.path(folder,"review_effects.tsv"))

# 39t7.2  Recompute the independent 4D and 4E panel labels ----------------
# The developmental fold is the adult-to-P13 control ratio in trans.
# That same reference number accompanies the long-cis row of each mark.
primary <- resampled[partition=="fixedctrl" & width==4L & regime!="shortcis"]
fold <- primary[regime=="trans",.(ratio=score_ctrl[timepoint=="adult"]/score_ctrl[timepoint=="P13"]),by=mark]
primary <- merge(primary,fold,by="mark")
panel <- primary[,.(timepoint,mark,regime,selfassoc_score_WT=round(score_ctrl,4),
         selfassoc_score_KO=round(score_mut,4),log2_KO_over_WT=round(log2_mut_over_ctrl,4),
         jk_seg_se=round(jk_seg_se,4),boot_lo=round(boot_lo,4),boot_hi=round(boot_hi,4),
         dev_fold_adult_over_P13_trans=round(ratio,3))]
print(panel)
write_precise(panel,file.path(folder,"figure4.tsv"))

# 39t7.3  Use the separate Figure 3F and 3G equal-cell definition --------
# A mean of 16 rank-cell means need not match pooling their contacts and
# denominators. Exclude outlier labels 0 and 41 under both definitions.
matrix_means <- function(x,high=4L,low=4L) {
    top <- (41L-high):40L+1L
    bottom <- seq_len(low)+1L
    hh <- mean(x[top,top,drop=FALSE],na.rm=TRUE)
    off <- (mean(x[top,bottom,drop=FALSE],na.rm=TRUE)+mean(x[bottom,top,drop=FALSE],na.rm=TRUE))/2
    c(hh=hh,hl=off)
}
rows <- maps <- list()
for (stage in c("adult","P13")) {
    ctrl <- readRDS(file.path(folder,paste0(stage,"_ctrl_matrix.rds")))
    mut <- readRDS(file.path(folder,paste0(stage,"_mut_matrix.rds")))
    for (mark in marks) for (regime in c("trans","longcis","shortcis")) {
        for (partition in c("fixedctrl","own")) {
            key <- paste(mark,regime,partition,"lab",sep="_")
            wt <- ctrl[[key]]$mean
            ko <- mut[[key]]$mean
            value <- cbind(ctrl=matrix_means(wt),mut=matrix_means(ko))
            delta <- log2(value[,"mut"]/value[,"ctrl"])
            effect <- data.table(timepoint=stage,mark,regime,partition,corner_pct=10,
                           high_high=delta[1L],off_corner=delta[2L],net_score=delta[1L]-delta[2L])
            rows[[length(rows)+1L]] <- effect

            # Save the full inner 40 by 40 heat-map input and the common
            # 99th percentile and 98th percentile symmetric limits.
            ix <- 2:41
            a <- as.vector(log2(wt[ix,ix]))
            b <- as.vector(log2(ko[ix,ix]))
            positions <- data.table(row=rep(1:40,40L),column=rep(1:40,each=40L))
            cells <- cbind(positions,timepoint=stage,mark=mark,regime=regime,partition=partition,
                  ctrl=a,mut=b,delta=b-a)
            cells[, `:=`(signal_limit=quantile(abs(c(a,b)),.99,na.rm=TRUE,names=FALSE),
                         delta_limit=quantile(abs(b-a),.98,na.rm=TRUE,names=FALSE))]
            maps[[length(maps)+1L]] <- cells
        }
    }
}
equal <- rbindlist(rows)
effects <- merge(equal,lab[width==4L,.(timepoint,mark,regime,partition,pixel_score=net_score)],
                 by=setdiff(keys,"width"))
effects[, difference := net_score-pixel_score]
print(effects[timepoint=="adult" & partition=="fixedctrl" & regime!="trans"])
write_precise(effects,file.path(folder,"decomposition.tsv"))
write_precise(rbindlist(maps),file.path(folder,"display_cells.tsv.gz"))
cat("Saved label-mask effects and two scoring conventions in",folder,"\n")
