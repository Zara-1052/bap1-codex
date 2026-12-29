# 31_panels/section_31b4_mark_profiles.R
# Which mark changes were measured in the same 25 kb positions as control PC1?
# Unit  one autosomal Cooler bin in each merged ChIP track and age
# Inputs  39t1 bin coordinates, twelve reference BigWigs and the 250123 blacklist
# Outputs  tables/homer/{age}_{mark}_{group}.rds and mark_profiles.tsv
# Working directory  research/R. Rscript 31_panels/section_31b4_mark_profiles.R

source("31_panels/panel_intervals.R")
source("shared/decimal_input.R")
source("shared/precision.R")
source("30_loops/acetylation_signal.R")
lab <- Sys.getenv("LAB_RS","/data2/rs_256")
bw <- file.path(lab,"hic/ref_bigwigs")
files <- c(K119ub="H2AK119ub",K27me3="H3K27me3",K27ac="H3K27ac")
out <- "31_panels/tables/homer"
positions <- readRDS("39_trans/tables/saddle/bins.rds")$positions[autosome==TRUE]
black <- read_autosomes(file.path(lab,"hic/cool/paper/reference/masks/250123blacklist.bed"))
positions[,blacklist := hits(positions,black)]
print(positions[,.(bins=.N,bases=sum(as.numeric(end-start))),by=blacklist])

# 31b4.1  Score the original runs at native resolution
# The historical 25 kb tracks used the exact BigWig mean, so no
# precomputed summary is consulted here. Check the amount covered for
# every bin before doing any division. Keep bins of zero signal.
measure_track <- function(path) {
    result <- copy(positions[,.(chrom,start,end,bin_id,blacklist)])
    for (ch in autosomes) {
        d <- read_bigwig(path,ch)
        loc <- which(result$chrom==ch)
        query <- copy(result[loc])
        query[,end := pmin(end,attr(d,"chrom_length"))]
        stopifnot(all(query$end>query$start))
        observed <- mean_at_arms(query,d)
        result[loc,c("observed_bp","value") := list(observed$bases,observed$signal)]
    }
    stopifnot(all(is.finite(result$value)),all(result$observed_bp<=result$end-result$start))
    result
}

# 31b4.2  The trans reference and mark saddle use different files
# One decimal export separates the raw mean and the trans comparison.
# For the saddle, apply an additional blacklist after loading the first
# export, then reproduce the second text transfer before ranking.
prepare_track <- function(age,mark,group) {
    code <- files[[mark]]
    stem <- if (age=="adult") paste0(code,if(group=="ctrl") "Ctrl" else "Mut") else
                                paste0("P12_",code,"_",group)
    path <- file.path(bw,paste0(stem,".bw"))
    d <- measure_track(path)
    d[,trans_input := reparse_decimal(data.frame(value=value))$value]
    masked <- d$trans_input
    masked[d$blacklist] <- NA_real_
    d[,saddle_input := reparse_decimal(data.frame(value=masked))$value]
    key <- paste(age,mark,group,sep="_")
    saveRDS(d,file.path(out,paste0(key,".rds")))
    summary <- d[,.(age,mark,group,rows=.N,masked=sum(blacklist),zero=sum(value==0),
                   partial=sum(observed_bp<end-start),mean=mean(value),path,
                   sha256=digest::digest(file=path,algo="sha256"))]
    cat("Saved",key,nrow(d),"bins,",sum(d$blacklist),"masked in the saddle\n")
    summary
}
adult_control <- prepare_track("adult","K27ac","ctrl")
print(adult_control)
profiles <- list(adult_control)
for (age in c("adult","P13")) for (mark in names(files)) for (group in c("ctrl","mut")) {
    if (age=="adult" && mark=="K27ac" && group=="ctrl") next
    profiles[[length(profiles)+1L]] <- prepare_track(age,mark,group)
}
write_precise(rbindlist(profiles),file.path(out,"mark_profiles.tsv"))
cat("Saved the mark profile summaries in",out,"\n")
