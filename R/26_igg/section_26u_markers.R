# 26_igg/section_26u_markers.R
# Are the IgG tracks consistent with recombination at Bap1? Do
# markers of the Cre transgene point to the same conclusion?
# Unit: a full track and a named core region with its two flanks.
# Inputs: both IgG files, 12 adult ATAC and 12 adult ub tracks and
# the non-N bases in the laboratory masked reference.
# Outputs: tables/markers/ sums and contrasts, exact intervals under
# two count approximations, 500 bp profiles and genotype medians.
# Working directory: research/R
# Rscript 26_igg/section_26u_markers.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("26_igg/signal_integral.R")
out <- "26_igg/tables/markers"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
fasta <- Sys.getenv("BAP1_MASKED_FASTA","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa")
plots <- Sys.getenv("BAP1_PLOT_DIR","/data/rs_256/genomewide_plots")
atac <- paste0("ATAC",rep(c("ctrl","mut"),each=6L),1:6)
tracks <- c(igg_paths(),setNames(file.path(plots,paste0(atac,".bw")),atac),ub_paths())
window <- data.table(marker=c("Atoh1","insertion","Bap1"),chrom=c("chr6","chr8","chr14"),
          start=c(64725000L,49660000L,31254032L),end=c(64735000L,49835000L,31256791L),
          flank1_start=c(63725000L,47660000L,31243400L),flank1_end=c(64725000L,49660000L,31253400L),
          flank2_start=c(64735000L,49835000L,31257400L),flank2_end=c(65735000L,51835000L,31267400L))
profile_edges <- seq.int(64700000L,64760000L,by=500L)
deletion <- .35

# 26u.1  Express Atoh1 signal per genomic bp and Bap1 per non-N bp ----
# The Atoh1 and insertion indicators are scale-free within a track.
# Coverage in the Bap1 core tests a different prediction. The interval
# follows the earlier zero-based version in 63a. Section 26v checks
# the verifier's one-base-shorter start.
window[,length:=end-start]
window[,flank:=flank1_end-flank1_start+flank2_end-flank2_start]
window[marker=="Bap1",length:=readable_bases(fasta,chrom,start,end)]
window[marker=="Bap1",flank:=readable_bases(fasta,chrom,flank1_start,flank1_end)+
                            readable_bases(fasta,chrom,flank2_start,flank2_end)]
print(window)
write_precise(window,file.path(out,"intervals.tsv"))
rows <- profiles <- list()
for (name in names(tracks)) {
  current <- copy(window)
  for (i in seq_len(nrow(current))) {
    w <- current[i]
    d <- chromosome_curve(tracks[[name]],w$chrom)
    core <- window_area(d,w$start,w$end)
    flank_area <- window_area(d,w$flank1_start,w$flank1_end)+window_area(d,w$flank2_start,w$flank2_end)
    current[i,c("signal","background"):=list(core,flank_area)]
    if(w$marker=="Atoh1") {
      area <- diff(at_boundary(d,profile_edges))
      profile <- data.table(track=name,bin_start=head(profile_edges,-1L),signal_over_flank=area/500/(flank_area/w$flank))
      profiles[[name]] <- profile
      central <- profile[bin_start>=w$start & bin_start<w$end]
      top <- central[which.max(signal_over_flank)]
    }
  }
  current[,ratio:=(signal/length)/(background/flank)]
  group <- if (startsWith(name,"IgG")) "IgG" else if (startsWith(name,"ATAC"))
        if(grepl("ctrl",name))"ATAC_ctrl" else "ATAC_mut" else
        if(grepl("Ctrl",name))"ub_ctrl" else "ub_mut"
  rows[[name]] <- data.table(track=name,group,
     atoh1_sum=current$signal[1L],atoh1_flank_sum=current$background[1L],atoh1_density_ratio=current$ratio[1L],
     atoh1_max500_bin=top$bin_start,atoh1_max500_over_flank=top$signal_over_flank,
     insertion_density_ratio=current$ratio[2L],bap1_core_sum=current$signal[3L],
     bap1_flank_sum=current$background[3L],bap1_core_flank_density_ratio=current$ratio[3L])
  cat(format(Sys.time()),name,"Atoh1 peak",top$bin_start,"Bap1 ratio",current$ratio[3L],"\n")
}
observed <- rbindlist(rows)
profile <- rbindlist(profiles)
write_precise(profile,file.path(out,"atoh1_profile_500bp.tsv"))

# 26u.2  Compare the observed core count with a deletion-level ratio ----
# Each count conversion is an assumption. Map the Clopper–Pearson
# interval on the core proportion to a ratio of per-base rates.
# Approximate fragments have meaning only for the unscaled IgG files.
a <- window[marker=="Bap1",length]
b <- window[marker=="Bap1",flank]
p0 <- deletion*a/(deletion*a+b)
for (unit in c(300,150)) {
  kc <- round(observed$bap1_core_sum/unit)
  kf <- round(observed$bap1_flank_sum/unit)
  lower <- upper <- probability <- rep(NA_real_,length(kc))
  for (i in which(kc+kf>0L)) {
    interval <- binom.test(kc[i],kc[i]+kf[i])$conf.int
    ratio <- interval/(1-interval)*b/a
    lower[i] <- ratio[1L]
    upper[i] <- ratio[2L]
    probability[i] <- pbinom(kc[i]-1L,kc[i]+kf[i],p0,lower.tail=FALSE)
  }
  fields <- paste0(c("core_frag_approx_","flank_frag_approx_","bap1_ratio_lo_","bap1_ratio_hi_",
                       "p_vs_deletion0.35_"),unit)
  observed[,(fields):=list(kc,kf,lower,upper,probability)]
}
print(observed[group=="IgG"])
write_precise(observed,file.path(out,"genotype_markers.tsv"))

# 26u.3  Compare each IgG profile to the labelled control and mutant groups ----
# Plotting-track names are the labels used for this historical check.
# This does not establish the genotype of either IgG sample.
measures <- c("atoh1_density_ratio","atoh1_max500_over_flank","insertion_density_ratio",
              "bap1_core_flank_density_ratio")
long <- melt(observed,id.vars=c("track","group"),measure.vars=measures,variable.factor=FALSE)
statistics <- long[,.(min=min(value),median=median(value),max=max(value)),by=.(group,variable)]
profile[observed,on="track",group:=i.group]
profile[,series:=ifelse(group=="IgG",track,group)]
medians <- profile[,.(signal=median(signal_over_flank)),by=.(bin_start,series)]
wide <- dcast(medians,bin_start~series,value.var="signal")
wide[,show:=rowSums(as.matrix(.SD)>5)>0,.SDcols=setdiff(names(wide),"bin_start")]
print(wide[show==TRUE])
write_precise(statistics,file.path(out,"marker_ranges.tsv"))
write_precise(wide,file.path(out,"atoh1_group_profiles.tsv"))
cat("Saved marker and flank measurements in",out,"\n")
