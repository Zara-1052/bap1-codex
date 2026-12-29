# 37_nuclear/section_37w1_early_library_means.R
# Which nuclear comparisons actually use the two uncertain early H2A.Z libraries?
# Unit  one locus or one within-library comparison, before genotype fitting
# Inputs  37l–o memberships and measurements, 02d alternative assignments,
#         41/42 nearest-window signals and 37m1 source keys
# Outputs  37_nuclear/identity/{assignments.rds,locus.tsv.gz,summary.tsv,
#          phenotype.tsv,timing.tsv.gz,strength.tsv.gz,midpoint.tsv.gz}
# Working directory  research/R. Rscript 37_nuclear/section_37w1_early_library_means.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("shared/precision.R")
source("37_nuclear/regulatory_sites.R")
source("37_nuclear/weighted_sites.R")
setDTthreads(1L)
out <- "37_nuclear/identity"
dir.create(out,showWarnings = FALSE)
folder <- "37_nuclear/tables"
marks <- c("zac","zub")
files <- c(recorded = "02_chromatin_signals/tables/chromatin_tracks.tsv",
          exchange = "02_chromatin_signals/identity/exchange.tsv",
          exclude = "02_chromatin_signals/identity/exclude.tsv")
old <- subset(nuclear_tracks(),mark %in% marks)
ambiguous <- c("early_zac_mut_all_3","early_zub_mut_all_2")

# 37w1.1  Keep the verified adult collection labels from 37l
# Swapping mark assignments changes no signal measurement. Omitting
# both libraries changes the number of early mutant observations.
assignments <- lapply(files,function(file) {
    catalog <- fread(file)[role == "primary" & mark %in% marks]
    x <- old[old$track %in% catalog$track,]
    stopifnot(setequal(x$track,catalog$track))
    x$mark <- catalog$mark[match(x$track,catalog$track)]
    x
})
stopifnot(identical(assignments$recorded$track,assignments$exchange$track),
          setequal(assignments$recorded$track[old$mark != assignments$exchange$mark],ambiguous),
          setequal(setdiff(old$track,assignments$exclude$track),ambiguous))
saveRDS(assignments,file.path(out,"assignments.rds"))
print(rbindlist(assignments,idcol = "version")[stage == "early",.N,by = .(version,condition,mark)])

# 37w1.2  Repeat each single-locus estimate and descriptive group summary
# Use the same transferred 37l1 values, with a 0.25 offset in both arms.
measurements <- readRDS(file.path(folder,"matched_profiles.rds"))
labels <- readRDS(file.path(folder,"locus_membership.rds"))
loci <- summaries <- list()
for (version in names(assignments)) {
    samples <- as.data.table(assignments[[version]])[stage == "early"]
    for (label in marks) {
        ctrl <- samples[mark == label & condition == "ctrl",track]
        mut <- samples[mark == label & condition == "mut",track]
        mean_signal <- function(ids) Reduce("+",as.list(measurements[,..ids])) / length(ids)
        a <- mean_signal(ctrl)
        b <- mean_signal(mut)
        name <- paste0("early_",label)
        z <- log2((b + .25)/(a + .25))
        key <- paste(version,label)
        loci[[key]] <- cbind(measurements[,.(panel,source_index,chrom,start,end)],
                         data.table(version,measurement = name,control = a,mutant = b,delta = z))
        summaries[[key]] <- rbindlist(lapply(names(labels),function(group) {
            y <- z[labels[[group]]]
            data.table(version,measurement = name,group,n = length(y),positive = sum(y > 0),negative = sum(y < 0),
                 mean = mean(y),median = median(y),p25 = quantile(y,.25),p75 = quantile(y,.75))
        }))
    }
}
summary <- rbindlist(summaries)
print(summary[group %in% c("etv_loss","etv_gain","enh","gene")])
write_precise(rbindlist(loci),file.path(out,"locus.tsv.gz"))
write_precise(summary,file.path(out,"summary.tsv"))

# 37w1.3  Keep every individual library value for the panel tests
# One response is the log of the site average. The other averages
# logged values. Pair the specified sets within the same library.
libraries <- fread(file.path(folder,"phenotype_libraries.tsv.gz"))[mark %in% marks]
pairs <- data.table(first = c("etv_loss","loss_no_TSS","loss_no_domain","enh","strong","weak","strong",
                              "ac_long","enh_lab","lab","enh"),
                    second = c("etv_gain","gain_no_TSS","gain_no_domain","gene","NC","NC","weak",
                               "ac_short","enh_other","gene","hgd"))
comparisons <- rbind(data.table(first = names(labels),second = "none"),pairs)
results <- list()
for (i in seq_len(nrow(comparisons))) {
    first <- comparisons$first[i]
    second <- comparisons$second[i]
    a <- libraries[panel == first]
    b <- libraries[panel == second]
    if (nrow(b)) stopifnot(identical(a$track,b$track))
    for (method in c("signal","log")) {
        read <- function(d) if (method == "signal") log2(d$value) else d$log_value
        z <- read(a)
        if (nrow(b)) z <- z - read(b)
        results[[paste(i,method)]] <- data.table(group1 = first,group0 = second,method,
                             track = a$track,value = z)
    }
}
write_precise(rbindlist(results),file.path(out,"phenotype.tsv"))

# 37w1.4  Reuse every pre-genotype difference from 37m2 and 37o
# Neither the public timing quantiles nor the midpoint weights use a
# Bap1 histone label. No interval is reassigned in these sensitivities.
timing <- rbindlist(lapply(c("lineage","frank"),function(name) {
    x <- readRDS(file.path(folder,paste0(name,"_timing_all.rds")))
    x[mark %in% marks,.(panel,regime,score,stratified_by,method,track,value = contrast)]
}))
midpoint <- fread(file.path(folder,"midpoint_libraries.tsv.gz"))[mark %in% marks,
                  .(panel,adjustment,strength,contrast,method,track,value)]
write_precise(timing,file.path(out,"timing.tsv.gz"))
write_precise(midpoint,file.path(out,"midpoint.tsv.gz"))

# 37w1.5  The 37n library export was specific to H3K27ac
# Recover the H2A.Z responses from the stored locus weights. Rebuild
# the percentile scale on all eligible sites before selecting any tail.
weights <- readRDS(file.path(folder,"strength_weights.rds"))
strength <- list()
for (name in c("lineage","frank")) {
    panel <- fixed_timing(name,folder,old)
    ranks <- site_percentiles(panel$signal)
    panel$dna <- list()
    selected <- weights[panel == name]
    for (label in unique(selected$subset)) {
        use <- selected[subset == label]
        index <- match(use$source_index,panel$sites$source_index)
        stopifnot(!anyNA(index),!anyDuplicated(index))
        high <- low <- numeric(nrow(ranks))
        high[index] <- use$high
        low[index] <- use$low
        arms <- list(high = weighted_values(high,panel,ranks),low = weighted_values(low,panel,ranks))
        values <- weighted_contrast(arms,c("high","low"),old,NULL)
        strength[[paste(name,label)]] <- values[,.(panel = name,subset = label,method,track,value = contrast)]
    }
}
write_precise(rbindlist(strength),file.path(out,"strength.tsv.gz"))
cat("Saved the recorded and alternative assignments, locus values and all pre-fit contrasts in",out,"\n")
