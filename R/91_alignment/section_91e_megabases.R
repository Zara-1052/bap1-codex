# 91_alignment/section_91e_megabases.R
# Does filtering create the largest regional changes in quiet H2AK119ub?
# Unit  1 Mb interval, pooled within a collection date or a laboratory pair
# Inputs  91a library assignments, 91c quiet territory and counts by filter
# Outputs  91_alignment/tables/{megabase_*,low_fraction_*,chr8_block_*}
# Working directory  research/R. Rscript 91_alignment/section_91e_megabases.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
# BAP1_PEAK_START=workbook selects the corrected labels from 92o3.
# Raw laboratory counts and sample definitions stay on their original paths.
source("92_provenance/overlay_paths.R")
original_panel <- "91_alignment/tables"
out <- if (workbook_start) file.path(overlay_root,"alignment") else original_panel
libs <- fread(file.path(original_panel,"libraries.tsv"),colClasses="character")
territory <- fread(file.path(out,"quiet_bp.tsv"))
files <- file.path(out,"filters",paste0(libs$lib,".rds"))
names(files) <- libs$lib
ub <- "H2AK119ubLate"
minimum <- 200000L
window <- c(30L,42L)

# 91e.1  Within each pair, subtract the genotype change in quiet share -----
# Count midpoints in quiet DNA. Use readable depth as denominator even for
# excluded blocks. Require both genotypes before calculating a log ratio.
d <- rbindlist(lapply(files,function(f) readRDS(f)$maps),idcol="lib")
d[libs,on="lib",`:=`(mark=i.mark,pair=i.pair,genotype=i.genotype)]
z <- d[,.(q=sum(quiet),n=sum(readable)),by=.(mark,setting,pair,genotype,chrom,mb)]
z[,total:=sum(n),by=.(mark,setting,pair,genotype)]
# For the low-quality-only comparison use the F0 denominator. It cancels
# after centering, but the uncentered shifts have different interpretations.
z[,denominator:=as.numeric(total)]
z[setting=="L30",denominator:=NA_real_]
f0 <- unique(z[setting=="F0",.(mark,pair,genotype,f0=total)])
z[f0,on=.(mark,pair,genotype),f0:=i.f0]
z[setting=="L30",denominator:=f0]
pairs <- dcast(z,mark+setting+pair+chrom+mb~genotype,value.var=c("q","n","total","denominator"))
missing <- pairs[is.na(q_ctrl) | is.na(q_mut)]
pairs <- pairs[!is.na(q_ctrl) & !is.na(q_mut)]
pairs[,shift:=log2((sum(q_mut)/denominator_mut[1])/(sum(q_ctrl)/denominator_ctrl[1])),
      by=.(mark,pair,setting)]
pairs[,lr:=log2(((q_mut+.5)/denominator_mut)/((q_ctrl+.5)/denominator_ctrl))-shift]
pairs[territory,on=.(chrom,mb),quiet_bp:=i.quiet_bp]
stopifnot(!anyNA(pairs$quiet_bp))
write_precise(unique(missing[,.(mark,pair)]),file.path(out,"megabase_unpaired.tsv"))
write_precise(pairs,file.path(out,"megabase_by_pair.tsv.gz"))
eligible <- pairs[quiet_bp>=minimum]
print(head(eligible[mark==ub & setting=="Q30D",.(chrom,mb,pair,q_mut,q_ctrl,shift,lr)]))

# 91e.2  Fix loss and gain regions under the original Q30D definition -------
# Average log ratios equally across pairs. Use the same 20 and 100
# H2AK119ub extrema for every other mark and filtering strategy.
means <- eligible[,.(score=mean(lr),n_pairs=.N),by=.(mark,setting,chrom,mb)]
base <- means[setting=="Q30D",.(mark,chrom,mb,reference=score)]
means[base,on=.(mark,chrom,mb),reference:=i.reference]
tail_order <- base[mark==ub][order(reference)]
tail_order[,`:=`(loss20=.I<=20L,loss100=.I<=100L,gain20=.I>.N-20L)]
if (anyDuplicated(tail_order$reference)) print(tail_order[duplicated(reference)])
means[tail_order,on=.(chrom,mb),`:=`(loss20=i.loss20,loss100=i.loss100,gain20=i.gain20)]
means[,difference:=score-reference]
stopifnot(!anyNA(means))
summary <- means[setting!="L30",.(n_pairs=unique(n_pairs),n_mb=.N,
                    r_with_Q30D=cor(score,reference),sd_map=sd(score),
                    mean_abs_change=mean(abs(difference)),p99_abs_change=quantile(abs(difference),.99),
                    mean_at_ub_20_loss=mean(score[loss20]),Q30D_at_ub_20_loss=mean(reference[loss20])),
                by=.(mark,setting)]
write_precise(means,file.path(out,"megabase_all_marks.tsv.gz"))
write_precise(summary,file.path(out,"megabase_all_marks_filters.tsv"))

# 91e.3  Compare maps and consistency across the adult dates ----------------
between_pairs <- function(d) {
    wide <- dcast(d,chrom+mb~pair,value.var="lr")
    m <- cor(as.matrix(wide[,!c("chrom","mb")]))
    m[upper.tri(m)]
}
agreement <- eligible[mark==ub & setting!="L30",
              .(between_pair_r_min=min(between_pairs(.SD))),by=setting]
u <- means[mark==ub]
u[,cre:=chrom=="chr8" & mb %between% window]
profiles <- u[,.(n_mb=.N,r_with_Q30D=cor(score,reference),sd=sd(score),
                mean_20_loss=mean(score[loss20]),mean_100_loss=mean(score[loss100]),
                mean_20_gain=mean(score[gain20]),mean_chr8_30_43=mean(score[cre]),
                n_chr8_blk=sum(cre),max_abs_change_vs_Q30D=max(abs(difference))),by=.(mark,setting)]
profiles[agreement,on="setting",between_pair_r_min:=i.between_pair_r_min]
profiles[setting=="L30",`:=`(setting="L30_only(F0 totals)",max_abs_change_vs_Q30D=NA_real_)]
print(profiles)
write_precise(profiles,file.path(out,"megabase_ub_filters.tsv"))
extreme <- u[setting=="F0"][order(difference)]
write_precise(rbind(head(extreme,5),tail(extreme,5)),file.path(out,"megabase_extreme_changes.tsv"))

# 91e.4  Where is the fraction of low-quality quiet fragments altered? ------
low <- dcast(eligible[mark==ub & setting %in% c("L30","F0")],pair+chrom+mb~setting,value.var=c("q_mut","q_ctrl"))
low[,lr:=log2(((q_mut_L30+.5)/(q_mut_F0+1))/((q_ctrl_L30+.5)/(q_ctrl_F0+1)))]
maps <- dcast(u[setting %in% c("F0","Q15","Q30D","L30")],chrom+mb~setting,value.var="score")
setnames(maps,c("Q30D","L30"),c("Q30D_opus","L30_only"))
maps[low[,.(value=mean(lr)),by=.(chrom,mb)],on=.(chrom,mb),lowfrac_mut_vs_ctrl:=i.value]
maps[tail_order,on=.(chrom,mb),`:=`(loss20=i.loss20,loss100=i.loss100,gain20=i.gain20)]
low_summary <- maps[,.(all=mean(lowfrac_mut_vs_ctrl),loss20=mean(lowfrac_mut_vs_ctrl[loss20]),
               loss100=mean(lowfrac_mut_vs_ctrl[loss100]),gain20=mean(lowfrac_mut_vs_ctrl[gain20]),
               spearman=cor(lowfrac_mut_vs_ctrl,Q30D_opus,method="spearman"))]
print(low_summary)
low_wide <- dcast(low,chrom+mb~pair,value.var="lr")
low_cor <- cor(as.matrix(low_wide[,!c("chrom","mb")]))
write_precise(as.data.table(low_cor,keep.rownames="pair"),file.path(out,"low_fraction_correlations.tsv"))
write_precise(low_summary,file.path(out,"low_fraction_summary.tsv"))
write_precise(maps,file.path(out,"megabase_ub_maps.tsv.gz"))

# 91e.5  The chromosome 8 region is absent from the quiet analysis ---------
# Return to all readable midpoints inside [30,43) Mb. The other calculation
# uses fragment starts, all autosomal pairs, and averages library shares
# before taking genotype ratios. The two denominators answer different questions.
block <- pairs[mark==ub & chrom=="chr8" & mb %between% window,
            .(value=log2((sum(n_mut)/total_mut[1])/(sum(n_ctrl)/total_ctrl[1]))),by=.(setting,pair)]
block_summary <- block[,.(chr8_30_43_readable_log2_mut_ctrl_mean=mean(value),
                          min=min(value),max=max(value),n_pairs=.N),by=setting]
block_summary <- merge(block_summary,dcast(block,setting~paste0("pair_",pair),value.var="value"),by="setting")
starts <- rbindlist(lapply(files[libs[mark==ub,lib]],function(path) readRDS(path)$block))
starts[,`:=`(share_block_low=block_low/total,share_block_high=block_high/total,
             lowfrac_block=block_low/block_all,lowfrac_genome=total_low/total)]
rate_ratio <- function(x,gt) log2(mean(x[gt=="mut"])/mean(x[gt=="ctrl"]))
dates <- starts[,.(mut=paste(lib[genotype=="mut"],collapse=","),ctrl=paste(lib[genotype=="ctrl"],collapse=","),
                   log2_low=rate_ratio(share_block_low,genotype),log2_high=rate_ratio(share_block_high,genotype),
                   log2_low_within_lowmapq=rate_ratio(block_low/total_low,genotype),
                   mut_block_low=sum(block_low[genotype=="mut"]),ctrl_block_low=sum(block_low[genotype=="ctrl"])),
               by=date]
print(block_summary)
print(dates)
write_precise(block_summary,file.path(out,"megabase_chr8_block.tsv"))
write_precise(starts,file.path(out,"chr8_block_per_library.tsv"))
write_precise(dates,file.path(out,"chr8_block_by_date.tsv"))
cat("Saved quiet and whole-block comparisons in",out,"\n")
