# Rscript verification/external/check_81abc.R
# Exact values and missingness against each independent original
# Parquet reconstructed in recover_81.py. Check the entire chromosome
# and the separately ordered R band objects. No prior profile cache.
source("81_joint_sites/band_profiles.R")
source("verification/core/compare.R")
source("shared/geo_records.R")
source("shared/precision.R")
old <- "../investigations/discordance/results"
profile <- file.path(Sys.getenv("BAP1_DISCORD_REF"),"profile")
ref <- read_tsv(file.path(old,"profile_files.tsv"))
data.table::setDTthreads(1L)
source_rows <- setNames(lapply(autosomes,function(chr) {
    path <- file.path(profile,paste0(chr,".parquet"))
    i <- match(chr,ref$chrom)
    if(file.size(path)!=ref$bytes[i] || file_sha(path)!=ref$sha256[i])
        stop("Recovered profile differs at ",path)
    read_parquet(path)
}),autosomes)
checks <- list()
for (chr in autosomes) {
    candidate <- read_joint_chromosome(chr)
    checks[[chr]] <- compare_tables(candidate,source_rows[[chr]],chr)
    cat(chr,nrow(candidate),"band measurements\n")
}
# The old join concatenated the 19 files and sorted by stable row ID
# for each width. Perform this ordering in memory to avoid materializing
# 10 additional copies of the same data in a different layout.
for (width in names(discord_zones)) {
    one <- lapply(source_rows,function(x) x[x$zone==width, setdiff(names(x),"zone")])
    reference <- as.data.frame(data.table::rbindlist(one))
    reference <- reference[order(reference$row),]
    stopifnot(all(reference$row==seq_len(nrow(reference))-1L))
    candidate <- readRDS(file.path(joint_root,"zones",paste0(width,".rds")))
    checks[[width]] <- compare_tables(candidate,reference,width)
    cat(width,nrow(candidate),"ordered loci\n")
}
result <- do.call(rbind,checks)
stopifnot(sum(result$failed)==0)
save_comparison(result,"verification/external/81abc_rebuilt.tsv")
