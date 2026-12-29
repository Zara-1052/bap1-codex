# Rscript verification/rna/check_65_cross_shares.R (mariner_env).
source("verification/rna/crossmark_checks.R")
library <- read_cross("audit_library_shares.tsv")
check(as_date_strings(library),as_date_strings(read_cross("class_shares_libraries.tsv",audit)),
      "audit 30 libraries")
d <- read_cross("audit_shares.tsv")
ref <- read_cross("class_shares.tsv",audit)
d$ctrl_mean_share <- round(d$ctrl_share,4)
d$mut_mean_share <- round(d$mut_share,4)
d$log2_mut_over_ctrl_mean_of_dates <- round(d$mean_of_dates,3)
check(d[names(ref)],ref,"audit date contrasts",c("mark","cls"))
x <- read_cross("midpoint_shares.tsv")
d <- read_cross("remote_density_change.tsv")
keys <- paste(x$sample,x$mapq)
change <- d[match(keys,paste(d$sample,d$mapq)),]
check(data.frame(correct=x$dens_remote),data.frame(correct=change$mm10),"corrected density")
x$dens_remote <- change$historical
ref <- read_cross("class_counts_verify.tsv",review)
check(as_date_strings(x[names(ref)]),as_date_strings(ref),"review historic densities",
      key=c("sample","mapq"))
ref <- read_cross("class_shares_verify.tsv",review)
s <- read_cross("share_summary.tsv")
check(s[names(ref)],ref,"review date contrasts",key=c("mark","mapq","cls"))
ref <- as_date_strings(read_cross("excess_by_date_verify.tsv",review))
excess <- as_date_strings(read_cross("excess_by_date.tsv"))
check(excess,ref,"review relative to each reference",key=c("mark","mapq","date"))
m <- aggregate(ref[4:ncol(ref)],ref[c("mark","mapq")],mean)
check(read_cross("mean_excess.tsv"),m,"review average of dates",key=c("mark","mapq"))

# Slopes and residuals were published in the log only. These fields
# are transcribed in original order from verify/logs/shares.log.
lines <- read_cross("control_lines.tsv")
check(round65(round65(lines[c("n","slope","intercept")],"slope",2),"intercept",3),
      data.frame(n=c(5,5,10,4,4,8),slope=c(-.06,.16,.91,.25,-.52,2.22),
         intercept=c(-5.427,-4.92,-4.482,-6.146,-5.944,-4.606)),"printed control lines")
r <- read_cross("mutant_residuals.tsv")
check(data.frame(residual=round(r$residual,3)),
      data.frame(residual=c(.43,.367,.509,.185,.26,.54,.937,.427,.61)),"printed residuals")
check(data.frame(mean=round(aggregate(residual~mark,r,mean)$residual,3)),
      data.frame(mean=c(.35,.629)),"printed mean residuals")
density <- read_cross("density.tsv")
density_fields <- grep("^dens_",names(density),value=TRUE)
check(round65(density[c("mark","genotype",density_fields)],density_fields,1),
      data.frame(mark=rep(c("H3K27ac","H3K27me3"),each=2),genotype=rep(c("ctrl","mut"),2),dens_ac_peak=c(8406.5,7169.4,233.6,371.7),dens_me3_peak=c(450.5,559.4,6884.3,5830.0),
                 dens_flank_me3=c(167.4,201.4,657.5,610.6),dens_flank_ac=c(454.8,506,136.4,218.8),
                 dens_remote=c(121.6,145.3,167.7,192.8)),"density table corrected versus printed",key=c("mark","genotype"))

# The overlap analysis counts full-span intersections. The main review
# used midpoint categories. Do not expect the two to be identical.
d <- subset(read_cross("neighbours.tsv.gz"),coordinate=="lab")
ref <- rows65("overlap")
check(d[c("peak_id","overlap_ac")],
      data.frame(peak_id=interval_id(ref$seqnames,ref$start,ref$end),overlap_ac=ref$overlap_ac),
      "4H one kb membership")
shares <- subset(read_cross("neighbour_shares.tsv"),coordinate=="lab")
for (key in c("overlap_ac","no_overlap_ac","all")) {
  ref <- rows65(paste0(key,"_ratio"))
  use <- switch(key,overlap_ac=d$overlap_ac,no_overlap_ac=!d$overlap_ac,all=rep(TRUE,nrow(d)))
  check(data.frame(index=which(use)-1L,ratio=d$ratio[use]),ref,paste(key,"per peak"),signed="ratio")
  check(shares[shares$subset==key,c("sample","sh")],rows65(paste0(key,"_shares")),paste(key,"overlaps"))
}
ref <- read_cross("overlap_subset_verify.tsv",review)
z <- subset(read_cross("neighbourhood.tsv"),coordinate=="lab")
check(round65(z[names(ref)],c("share_log2_mean_of_dates","depth_median_peak_log2"),3),ref,
      "all overlap subsets")
report_cross("shares")
