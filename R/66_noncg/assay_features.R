# 66_noncg/assay_features.R
# Keep native float32 rounding in averages and elementary log transforms.
# There are at most seven library values in any of these means.
source("66_noncg/pilot_measurements.R")
source("66_noncg/feature_tables.R")
float_mean <- function(table, fields, scale = 1) {
    stopifnot(length(fields) > 0L)
    sum <- float32(table[[fields[1]]] * scale)
    for (field in fields[-1L]) sum <- float32(sum + float32(table[[field]] * scale))
    float32(sum / length(fields))
}
log2_single <- function(x) {
    np <- reticulate::import("numpy", convert = FALSE)
    y <- array_from_file(np$log2(np$array(x, dtype = "float32")))
    stopifnot(max(abs(log2(x) - y)) < 2e-6)
    y
}

# A panel has one row per region. Add genotype means and changes, the
# log2 ratio with offset 0.25 and the log2 of the offset pooled level.
# The adult GST batch sensitivity keeps the later single-pair batch too.
mark_context <- function(q, tracks) {
    marks <- list(adult = c(pilot_histones, pilot_additional,"gst"),
                  P12 = c("ub","me3","ac","gst"), P13 = "gst")
    results <- list()
    for (age in names(marks)) for (label in marks[[age]]) {
        g <- tracks[stage == age & mark == label]
        subsets <- list(g[role %in% c("primary","reference")])
        if (age == "adult" && label == "gst") subsets <- c(subsets, split(g, g$batch))
        for (j in seq_along(subsets)) for (suffix in c("", "_w5")) {
            selected <- subsets[[j]]
            if (suffix != "" && !paste0(selected$track[1], suffix) %in% names(q)) next
            id <- paste(age, label, sep = "_")
            if (j > 1L) id <- paste(id, unique(selected$batch), sep = "_")
            id <- paste0(id, suffix)
            ctrl <- paste0(selected[condition == "ctrl", track], suffix)
            mut <- paste0(selected[condition == "mut", track], suffix)
            stopifnot(length(ctrl) == length(mut), length(ctrl) > 0)
            a <- float_mean(q, ctrl)
            b <- float_mean(q, mut)
            stopifnot(all(is.finite(a)), all(is.finite(b)))
            ratio <- float32(float32(b + .25) / float32(a + .25))
            pooled <- float32(.25 + float32(a + b) / 2)
            values <- data.table(ctrl = a, mut = b, diff = float32(b - a),
                                log = log2_single(ratio), mid = log2_single(pooled))
            setnames(values, paste(id,names(values),sep = "_"))
            results[[id]] <- values
        }
    }
    do.call(cbind, unname(results))
}
# Percentage points of 5mCG, 5hmCG and their sum in the same CpGs.
# The adult splits use two samples per arm instead of four.
cg_context <- function(q, samples) {
    adult <- samples$stage == "adult"
    groups <- list(P12 = samples$stage == "P12", adult = adult,
                   adult_female = adult & samples$sex == "female", adult_male = adult & samples$sex == "male",
                   adult_b1 = adult & samples$batch == 1L, adult_b2 = adult & samples$batch == 2L)
    result <- list()
    for (name in names(groups)) {
        ctrl <- samples$sample_id[groups[[name]] & samples$condition == "control"]
        mut <- samples$sample_id[groups[[name]] & samples$condition == "mutant"]
        stopifnot(length(ctrl) == length(mut), length(ctrl) > 0L)
        methyl <- function(ids) float_mean(q, paste0(ids, "_mc"), 100)
        hydroxy <- function(ids) float_mean(q, paste0(ids, "_hmc"), 100)
        a <- list(mCG = methyl(ctrl), hCG = hydroxy(ctrl))
        b <- list(mCG = methyl(mut), hCG = hydroxy(mut))
        a$modCG <- float32(a$mCG + a$hCG)
        b$modCG <- float32(b$mCG + b$hCG)
        for (label in names(a)) {
            id <- paste(name,label,sep = "_")
            z <- data.table(ctrl = a[[label]], mut = b[[label]], diff = float32(b[[label]] - a[[label]]),
                            mid = float32(b[[label]] + a[[label]]) / 2)
            setnames(z, paste(id,names(z),sep = "_"))
            result[[id]] <- z
        }
    }
    do.call(cbind, unname(result))
}

# The first four columns are EM-seq and the last four are WGBS. Within
# each, two control libraries precede two mutant libraries. Preserve
# each original rate and its observation count for the main contexts.
pilot_context <- function(q, n, m) {
    results <- list()
    for (context in pilot_predictors) {
        feature <- paste0("motif_",subsets[[context]])
        possible <- rowSums(q[, ..feature])
        x <- sum_context(n, context)
        y <- sum_context(m, context)
        stopifnot(all(x <= possible))
        results[[paste0("n_", context)]] <- as.integer(possible)
        for (j in 1:2) {
            columns <- (j - 1L) * 4L + 1:4
            count <- x[,columns]
            total <- y[,columns]
            value <- protected_percent(count,total)
            id <- paste(pilot_methods[j],context,sep = "_")
            a <- (value[,1] + value[,2]) / 2
            b <- (value[,3] + value[,4]) / 2
            # Alternative that pools the available observations within
            # genotype rather than giving both libraries equal weight.
            pooled <- function(i) protected_percent(rowSums(count[,i]),rowSums(total[,i]))
            stats <- list(min = matrixStats::rowMins(count), mean_n = rowMeans(count),
                  ctrl = a, mut = b, diff = b - a, mid = (b + a) / 2, pooldiff = pooled(3:4) - pooled(1:2))
            names(stats) <- paste(id,names(stats),sep = "_")
            results <- c(results,stats)
            if (context %in% c("CA","CAC","CC","CTC","CAother","CH")) for (i in 1:4) {
                key <- paste(id,pilot_mice[i],sep = "_")
                results[[key]] <- value[,i]
                results[[paste0(key,"_n")]] <- count[,i]
                results[[paste0(key,"_m")]] <- total[,i]
            }
        }
    }
    as.data.table(results)
}
# Join central and tiled non-CG observations in the same order as 66g1.
core_and_tiles <- function(file, field, use) {
    q <- array(0, c(sum(use),length(pilot_tracks),length(context_names)),
              dimnames = list(NULL,pilot_tracks,context_names))
    for (i in seq_along(pilot_tracks)) {
        path <- paste(pilot_tracks[i], field, sep = "/")
        entry <- rbind(read_region_matrix(file,paste0(path,"/core")),
                       read_region_matrix(file,paste0(path,"/tiles")))
        q[,i,] <- entry[use, ]
    }
    q
}
