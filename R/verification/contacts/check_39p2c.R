# Counts must be exact in every row, including all sparse coordinates.
# Dense matrix products and Cooler group sums differ in rounding order.
# Allow 1e-10 relative per multiplier and require identical ICE masks,
# bias exclusions and all six-digit written FitHiC terms.
source("verification/contacts/trans_checks.R")
source("39_trans/matched_counts.R")
folder <- file.path(out,"coarsened")
original <- readRDS(file.path(out,"source_bins.rds"))
tests <- list()
compare_counts <- function(name,expected) {
    file <- open_cooler(samples[id == name,path])
    on.exit(file$close())
    index <- cooler_index(file,100000L)
    reads <- lapply(seq_len(nrow(expected)),function(k) {
        x <- expected[k]
        start <- index$first_pixel[x$first_bin+1L]
        end <- index$first_pixel[x$past_bin+1L]
        take <- function(f) as.integer(cooler_values(file[[f]],start,end))
        i <- take("pixels/bin1_id")+1L
        j <- take("pixels/bin2_id")+1L
        n <- take("pixels/count")
        data.table(nonzero = length(i),sum = sum(n),hash = pixel_signatures(i,j,n))
    })
    rbindlist(reads)
}
for (name in chosen_maps()) {
    bins <- fread(file.path(folder,paste0(name,"_weights.tsv")))
    b <- original[[name]]
    use <- bins$chrom %in% autosomes & is.finite(bins$weight)
    bins[, raw_bias_written := as.numeric(sprintf("%.6f",fifelse(is.finite(weight),1/weight,1)))]
    scaled <- (1/bins$weight)/mean(1/bins$weight[use])
    bins[, matched_bias_written := as.numeric(sprintf("%.6f",scaled))]
    bins[, kept := use & scaled >= .5 & scaled <= 2]
    tests[[name]] <- check_columns(bins,b,paste(name,"weights"),"bin_id",
             fields = c("chrom","start","end","weight","kept","raw_bias_written","matched_bias_written"),
             relative = 1e-10,exact = c("start","end","raw_bias_written","matched_bias_written"))
    expected <- fread(file.path(folder,paste0(name,"_counts.tsv")))
    tests[[paste(name,"blocks")]] <- check_columns(expected,compare_counts(name,expected),paste(name,"pixel blocks"))
    write_comparisons(tests,paste0("39p2c_",name,".tsv"))
    tests <- list()
}
