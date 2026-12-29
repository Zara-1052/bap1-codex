# 92_provenance/section_92q1_atoh1_profile.R
# How specific is a local excess at the Atoh1 enhancer?
# Unit  signal summed over a fixed region or 500 bp bin in one laboratory BigWig
# Inputs  adult plotting tracks from 02a, earlier IgG and development tracks
# Outputs  92_provenance/tables/markers/{tracks,footprints,profile,profile_tops}.tsv
# Working directory  research/R. Rscript 92_provenance/section_92q1_atoh1_profile.R

source("92_provenance/marker_tracks.R")
root <- "/media/rs_256/anjali_tests/pearson_corr"
out <- "92_provenance/tables/markers"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
tracks <- track_registry(root)
coarse <- c(64725000L,64735000L)
bins <- seq.int(64715000L,64744500L,by=500L)
print(tracks[duplicated(file) | duplicated(file,fromLast=TRUE),.(id,path)])
write_precise(tracks,file.path(out,"tracks.tsv"))

# 92q1.1  The selected 1.5 kb region and its local background --------------
# The footprint omits 30 kb from the local reference. The initial profile
# instead used one Mb to each side of the 10 kb exclusion interval. Keep
# both denominators so a reader can see why their ratios differ.
measure_signal <- function(record) {
    runs <- read_bigwig(record$path,"chr6",63725000L,65735000L)
    near <- sites[chrom=="chr6",.(region,start,end)]
    values <- mapply(function(a,b) window_signal(runs,a,b),near$start,near$end)
    target <- values[1]
    baseline <- sum(values[2:3])
    density <- narrow_ratio(target,baseline)
    profile_reference <- (window_signal(runs,coarse[1]-1000000L,coarse[1])+
                          window_signal(runs,coarse[2],coarse[2]+1000000L))/2e6
    long <- window_signal(runs,coarse[1],coarse[2])
    y <- vapply(bins,function(b) window_signal(runs,b,b+500L),numeric(1))
    profile <- y/500/profile_reference
    top <- head(order(-profile,bins),4L)
    list(summary=data.table(id=record$id,track=record$path,footprint_density=target/1500,
             local_background_density=baseline/sum(sites$bp[2:3]),footprint_ratio=density,
             reference_density=profile_reference,window_sum=long,window_ratio=long/10000/profile_reference,
             max_bin=max(profile)),values=data.table(id=record$id,start=bins,sum=y,ratio=profile),
         tops=data.table(id=record$id,rank=1:4,start=bins[top],ratio=profile[top]))
}

# 92q1.2  Compare controls and mutants within a mark ----------------------
# The original screen asked for 64 tracks. The first fine-scale profile
# was restricted to 25. Save the complete series under both references.
first <- measure_signal(tracks[id=="earlier_IgG_aligned_reads_ctrl"])
print(first$summary)
print(first$tops)
all <- lapply(seq_len(nrow(tracks)),function(i) measure_signal(tracks[i]))
footprints <- rbindlist(lapply(all,"[[","summary"))
profile <- rbindlist(lapply(all,"[[","values"))
top <- rbindlist(lapply(all,"[[","tops"))
print(footprints[grepl("plotted_H2AK119ub",id),.(id,footprint_density,local_background_density,footprint_ratio)])
write_precise(footprints,file.path(out,"footprints.tsv"))
write_precise(profile,file.path(out,"profile.tsv"))
write_precise(top,file.path(out,"profile_tops.tsv"))
cat("Saved",nrow(footprints),"tracks and",nrow(profile),"fine-scale bins under",out,"\n")
