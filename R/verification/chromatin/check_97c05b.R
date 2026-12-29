source("verification/chromatin/discussion/check_display.R")

# Independent direct BAM-derived fragment and BigWig integrals. Exact
# discrete counts. The BigWig values have single precision. Multiplying
# each 50 bp bin by width and then summing in a different order allows
# 1e-7 signal bp absolute error plus 1e-13 relative. No changed signs.
dir <- file.path(proof,Sys.getenv("BAP1_BIVALENT_CHECK","source1"))
bins <- read_source(file.path(tables,"bivalent_bins.tsv.gz"))
old_bins <- read_source(file.path(dir,"bins.tsv.gz"))
stopifnot(all(old_bins$k4 %in% c("True","False")))
old_bins[,k4:=as.logical(k4)]
compare_tables("97c05b_bins",bins[,.(chrom,start,k4)],old_bins,c("chrom","start"))
stopifnot(all(bins$k4==bins$same_bin),all(bins$same_bin==bins$shared_base),
          all(bins$k4|bins$ac|bins$atac),all(bins$end-bins$start==50L))
counts <- fresh("bivalent_chromosomes")
direct <- read_source(file.path(dir,"bivalent.tsv"))
for (name in c("any_activity","k4_same_bin","k4_shared_base")) {
  r <- counts[definition==name,.(lib,chr,n_midpoint,intensity)]
  y <- if (name=="any_activity") direct[,.(lib,chr,n_midpoint=broad,intensity=signal_broad)] else
                          direct[,.(lib,chr,n_midpoint=narrow,intensity=signal_narrow)]
  compare_tables(paste0("97c05b_",name),r,y,c("lib","chr"),"intensity",1e-7,1e-13)
}
root <- "../investigations/ub_composition/results"
lib <- fresh("bivalent_libraries")[definition=="any_activity"]
known <- read_source(file.path(root,"library_shares.tsv"))[mark=="H2AK119ubLate"]
compare_tables("97c05b_counts",lib[,.(srr,n_midpoint,readable_n)],
                known[,.(srr,n_midpoint=n_bivalent,readable_n=readable_total)],"srr")
names <- read_source(file.path(root,"lab_scale_class_sums.tsv"))
compare_tables("97c05b_tracks",lib[,.(lib,intensity,readable_intensity)],
                names[,.(lib,intensity=bivalent,readable_intensity=readable)],
                "lib",c("intensity","readable_intensity"),1e-7,1e-13)
effects <- fresh("bivalent_effects")
print(effects)
print(bins[,.N,by=.(ac,k4,atac)])
cat("Bins in the original class without K4me3",sum(!bins$k4),"\n")
# Preserve both the statement and what actually ran. Compare the
# OPUS_REPORT numerical claims under the documented alternative.
statement <- readLines("../OPUS_REPORT.md")[190]
stopifnot(grepl("control H3K27me3 + H3K4me3 bins",statement,fixed=TRUE),
          grepl("overlapping H3K27me3 and H3K4me3",passage("N141"),fixed=TRUE))
primary <- effects[definition=="any_activity"]
literal <- effects[definition=="k4_same_bin"]
stopifnot(round(primary$midpoint,2)==-.15,round(primary$plotted,2)==-.43,
          all(effects$negative_midpoint==4),all(effects$negative_plotted==4))
write_precise(data.frame(original_bins=primary$bins,literal_bins=literal$bins,
        excluded=primary$bins-literal$bins,midpoint_change=literal$midpoint-primary$midpoint,
        plotted_change=literal$plotted-primary$plotted),file.path(proof,"97c05b_difference.tsv"))
