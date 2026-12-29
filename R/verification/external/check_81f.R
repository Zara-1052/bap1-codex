# Rscript verification/external/check_81f.R
# Exact chromosome, context, ordered positions, multiplicities, all
# single-precision sums, zero counts and structurally missing mouse
# columns. Use reconstructed source tables in BAP1_DISCORD_REF.
source("verification/core/compare.R")
source("81_joint_sites/pilot_positions.R")
source("shared/geo_records.R")
root <- Sys.getenv("BAP1_DISCORD_REF")
old <- "../investigations/discordance/results"
replay <- "verification/external/iterations/81"
folder <- Sys.getenv("BAP1_PILOT_OUT",pilot_directory)
positions <- read.delim(file.path(folder,"positions.tsv"),colClasses=c(pair="character"))
restored <- read.delim("verification/external/81_restored_positions.tsv",colClasses=c(pair="character"))
ref <- read_tsv(file.path(old,"pilot_files.tsv"))
tests <- list()
by_site <- c("chrom","context","method","pair")
for (chr in unique(positions$chrom)) {
    file <- file.path(root,"pilot",paste0(chr,".parquet"))
    given <- ref[ref$chrom==chr, ]
    stopifnot(file_sha(file)==given$sha256,file.size(file)==given$bytes)
    archive <- read.delim(file.path(replay,paste0(chr,".tsv")),colClasses=c(pair="character"))
    computed <- restored[restored$chrom==chr,]
    tests[[paste(chr,"recovered")]] <- compare_tables(computed,archive,
        paste(chr,"recovered"),by_site)
    tests[[paste(chr,"sites")]] <- compare_tables(positions[positions$chrom==chr, ],computed,
        paste(chr,"sites"),by_site)
    x <- readRDS(file.path(folder,paste0(chr,".rds")))
    y <- read_parquet(file)
    tests[[chr]] <- compare_tables(x,y,chr)
    cat(chr,nrow(x),"band rows",sum(computed$n),"selected occurrences across assays and pairings\n")
}
save_comparison(do.call(rbind,tests),"verification/external/81f_rebuilt.tsv")
