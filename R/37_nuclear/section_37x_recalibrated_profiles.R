# 37_nuclear/section_37x_recalibrated_profiles.R
# How much further do early H2A.Z estimates change after rescaling the individual tracks?
# Unit  one physical library on a fixed site group before the genotype fit
# Inputs  02f remeasured windows, 34j1 wider regions, 37l–o assignments and
#         37w apparent label effects at recorded heights
# Outputs  37_nuclear/identity/rescaled/{loci.tsv.gz,locus_summary.tsv,
#          libraries.rds,effects.tsv.gz,changes.tsv.gz,summary.tsv}
# Working directory  research/R. Rscript 37_nuclear/section_37x_recalibrated_profiles.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("shared/precision.R")
source("shared/identity_effects.R")
source("37_nuclear/regulatory_sites.R")
source("37_nuclear/weighted_sites.R")
source("37_nuclear/identity_contrasts.R")
setDTthreads(1L)
folder <- "37_nuclear/tables"
identity <- "37_nuclear/identity"
out <- file.path(identity,"rescaled")
dir.create(out,showWarnings = FALSE)
external <- "02_chromatin_signals/identity/rescaled"
measurements <- readRDS("34_regional/identity/repeated_heights.rds")
assignments <- readRDS(file.path(identity,"assignments.rds"))
loci <- readRDS(file.path(folder,"matched_profiles.rds"))
labels <- readRDS(file.path(folder,"locus_membership.rds"))
support <- readRDS(file.path(external,"windows.rds"))
weights <- readRDS(file.path(folder,"strength_weights.rds"))
mid <- readRDS(file.path(folder,"midpoint_weights.rds"))
files <- c(phenotype = "phenotype.tsv",timing = "timing.tsv.gz",strength = "strength.tsv.gz",midpoint = "midpoint.tsv.gz")
fixed <- lapply(files,function(file) fread(file.path(identity,file)))
older <- fread(file.path(identity,"effects.tsv.gz"))
marks <- c("zac","zub")

# 37x.1  Check genomic identities before using any recalibrated value
# The external centers use 1,001 bp measurements in single precision.
# The larger published sets retain the 10-digit 37l table instead.
reference <- readRDS(file.path(folder,"site_values.rds"))
for (key in c("panel","source_index","chrom","start","end")) {
    stopifnot(identical(reference[[key]],loci[[key]]))
}
nearby <- list()
for (name in c("frank","lineage")) {
    panel <- fixed_timing(name,folder,assignments$recorded)
    panel$dna <- list()
    key <- which(support$panel == name & support$window == "near")
    selected <- key[match(panel$sites$source_index,support$index_anchor[key])]
    stopifnot(!anyNA(selected),all(support$chrom[selected] == panel$sites$chrom),
         all(support$start[selected] == panel$sites$center - 500L),all(support$end[selected] == panel$sites$center + 501L))
    panel$updated <- lapply(names(measurements),function(id) {
        x <- readRDS(file.path(external,paste0(id,".rds")))[selected,,drop = FALSE]
        x[x < 0] <- 0
        stopifnot(all(x[,"recorded"] == panel$signal[,id]))
        x
    })
    names(panel$updated) <- names(measurements)
    panel$selection <- readRDS(file.path(folder,paste0(name,"_timing_indices.rds")))
    nearby[[name]] <- panel
}

# 37x.2  Repeat the 37l summaries on the unchanged panel definitions
# A changed pseudocount scale applies before averages and logarithms.
updated_loci <- function(version,ids) {
    x <- copy(loci[,ids,with = FALSE])
    for (id in ids) {
        adjusted <- measurements[[id]]$nuclear
        if (version %in% colnames(adjusted)) {
            x[, (id) := as.numeric(sprintf("%.10g",adjusted[,version]))]
        }
    }
    if (version == "recorded") for (id in ids) stopifnot(all(x[[id]] == loci[[id]]))
    x
}
panel_effects <- function(x) {
    signal <- as.matrix(x)
    by_group <- lapply(labels,function(rows) {
        y <- signal[rows,,drop = FALSE]
        list(signal = log2(colMeans(y)),log = colMeans(log2(y+.25)))
    })
    tests <- unique(fixed$phenotype[,.(group1,group0,method)])
    rbindlist(lapply(seq_len(nrow(tests)),function(i) {
        test <- tests[i]
        a <- by_group[[test$group1]][[test$method]]
        b <- if (test$group0 == "none") 0 else by_group[[test$group0]][[test$method]]
        cbind(test,data.table(track = names(a),value = a-b))
    }))
}

# 37x.3  Re-estimate timing, strength and matched site contrasts
# Reset the means, logged signals and ranks. The external ranks and
# matching weights are invariant to these lab sample assignments.
timing_effects <- function(panel) {
    x <- panel$signal
    y <- log2(x+.25)
    rbindlist(lapply(panel$selection,function(item) {
        a <- item$indices[item$group == 1L]
        b <- item$indices[item$group == -1L]
        z <- rbind(data.table(method = "ratio",track = colnames(x),
                     value = log2(colMeans(x[a,,drop = FALSE]) / colMeans(x[b,,drop = FALSE]))),
                   data.table(method = "average_log",track = colnames(x),
                     value = colMeans(y[a,,drop = FALSE]) - colMeans(y[b,,drop = FALSE])))
        cbind(item$tag[,.(panel,regime,score,stratified_by)],z)
    }))
}
arm_means <- function(selection,w,panel,ranks) {
    k <- match(selection$source_index,panel$sites$source_index)
    stopifnot(!anyNA(k),!anyDuplicated(k))
    weight <- numeric(nrow(ranks))
    weight[k] <- w
    weighted_values(weight,panel,ranks)
}
strength_effects <- function(name,panel,ranks,tracks) {
    selected <- weights[panel == name]
    rbindlist(lapply(unique(selected$subset),function(label) {
        z <- selected[subset == label]
        arms <- list(high = arm_means(z,z$high,panel,ranks),low = arm_means(z,z$low,panel,ranks))
        values <- weighted_contrast(arms,c("high","low"),tracks,NULL)
        values[,.(panel = name,subset = label,method,track,value = contrast)]
    }))
}
matched_effects <- function(name,panel,ranks,tracks) {
    contrast <- list(strong = c("strong 1","strong -1"),weak = c("weak 1","weak -1"),
                 strong_minus_weak = c("strong 1","strong -1","weak -1","weak 1"),
                 late_strength = c("strong 1","weak 1"),early_strength = c("strong -1","weak -1"))
    groups <- unique(mid[panel == name,.(panel,adjustment,strength)])
    results <- list()
    for (i in seq_len(nrow(groups))) {
        selected <- mid[groups[i],on = c("panel","adjustment","strength")]
        if (!all(selected$supported)) next
        arms <- split(selected,paste(selected$activity,selected$direction))
        estimates <- lapply(arms,function(d) arm_means(d,d$weight,panel,ranks))
        values <- rbindlist(lapply(contrast,function(terms) {
            z <- weighted_contrast(estimates,terms,tracks,NULL)
            z[,.(method,track,value = contrast)]
        }),idcol = "contrast")
        results[[as.character(i)]] <- cbind(groups[i],values)
    }
    rbindlist(results)
}

# 37x.4  Replace only the remapped values. A new scale may affect
# a control in addition to an exchanged mutant. Preserve all adult
# values and the tested order of the support and library records.
all_values <- results <- locus_results <- summaries <- list()
for (version in names(assignments)) {
    tracks <- assignments[[version]]
    changed <- tracks[tracks$track %in% names(measurements),]
    updated <- updated_loci(version,changed$track)
    replace <- list(phenotype = panel_effects(updated))
    for (mark in marks) {
        early <- tracks[tracks$stage == "early" & tracks$mark == mark,]
        x <- copy(loci[,early$track,with = FALSE])
        for (id in intersect(names(updated),early$track)) x[, (id) := updated[[id]]]
        average <- function(condition) {
            ids <- early$track[early$condition == condition]
            Reduce("+",as.list(x[,ids,with = FALSE])) / length(ids)
        }
        a <- average("ctrl")
        b <- average("mut")
        delta <- log2((b+.25)/(a+.25))
        key <- paste(version,mark)
        locus_results[[key]] <- cbind(loci[,.(panel,source_index,chrom,start,end)],
                     data.table(version,mark,control = a,mutant = b,delta))
        summaries[[key]] <- rbindlist(lapply(names(labels),function(group) {
            values <- delta[labels[[group]]]
            data.table(version,mark,group,n = length(values),positive = sum(values>0),
                negative = sum(values<0),mean = mean(values),median = median(values),
                p25 = quantile(values,.25),p75 = quantile(values,.75))
        }))
    }
    for (name in names(nearby)) {
        panel <- nearby[[name]]
        panel$signal <- panel$signal[,changed$track,drop = FALSE]
        for (id in changed$track) {
            z <- panel$updated[[id]]
            if (version %in% colnames(z)) panel$signal[,id] <- z[,version]
        }
        ranks <- site_percentiles(panel$signal)
        replace$timing <- rbind(replace$timing,timing_effects(panel))
        replace$strength <- rbind(replace$strength,strength_effects(name,panel,ranks,changed))
        replace$midpoint <- rbind(replace$midpoint,matched_effects(name,panel,ranks,changed))
    }
    for (study in names(files)) {
        d <- copy(fixed[[study]][track %in% tracks$track])
        update <- replace[[study]]
        fields <- setdiff(names(update),"value")
        stopifnot(!anyDuplicated(update,by = fields))
        index <- d[update,on = fields,which = TRUE]
        stopifnot(!anyNA(index),length(index) == sum(d$track %in% changed$track))
        if (version == "recorded") stopifnot(max(abs(d$value[index] - update$value)) < 1e-10)
        d[index,value := update$value]
        fit <- fit_libraries(d,tracks)
        key <- paste(version,study)
        all_values[[key]] <- d
        results[[key]] <- cbind(data.table(version,study),fit)
    }
    cat("Completed",version,"with",nrow(changed),"remeasured early libraries\n")
}
write_precise(rbindlist(locus_results),file.path(out,"loci.tsv.gz"))
write_precise(rbindlist(summaries),file.path(out,"locus_summary.tsv"))
saveRDS(all_values,file.path(out,"libraries.rds"))

# 37x.5  Separate the additional change in scale from the choice of
# which mark each file belongs to. Both versions keep the same libraries.
effects <- rbindlist(results,fill = TRUE)
keys <- c("version","study","design","mark","age")
original <- older[,.(version,study,design,mark,age,fixed = delta,lower = lo,upper = hi,perm = p_perm)]
impact <- merge(effects,original,by = keys)
stopifnot(nrow(impact) == nrow(effects),!anyDuplicated(impact,by = keys))
impact[, `:=`(scale_shift = delta-fixed,sign_change = sign(delta) != sign(fixed),
       interval_change = (lo > 0) != (lower > 0) | (hi < 0) != (upper < 0),
       permutation_change = (p_perm < .05) != (perm < .05))]
summary <- impact[,.(n = .N,signs = sum(sign_change),intervals = sum(interval_change),
       allocations = sum(permutation_change,na.rm = TRUE),max_abs = max(abs(scale_shift))),
       by = .(version,study,mark,method,age)]
print(summary[,.(n = sum(n),signs = sum(signs),intervals = sum(intervals)),by = .(version,age)])
write_precise(effects,file.path(out,"effects.tsv.gz"))
write_precise(impact,file.path(out,"changes.tsv.gz"))
write_precise(summary,file.path(out,"summary.tsv"))
cat("Saved recalibrated nuclear contrasts under",out,"\n")
