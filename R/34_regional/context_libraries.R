# 34_regional/context_libraries.R
# Shared between the main and historical group-level comparisons.
source("34_regional/mark_context.R")
source("34_regional/block_means.R")
context_assay <- function(profiles, selected, samples, ranking = "clean") {
    x <- as.matrix(profiles[, samples$track,with = FALSE])
    if (samples$mark[1] != "gst") return(x[selected, ])
    if (ranking == "eligible") return(apply(x[selected, ],2L,rank)/sum(selected))
    stopifnot(ranking == "clean")
    apply(x,2L,rank)[selected, ]/nrow(x)
}

# Estimate the high-minus-low H2AK119ub contrast among high and low
# H3K36me2 levels separately. The coefficient of the second difference
# is an interaction in percentage or percentile points.
corner_libraries <- function(y,samples,cells) {
    means <- regional_groups(100*y,cells[, .(k,u)])
    x <- means$mean
    keys <- means$key
    high <- x[keys$k == 5L & keys$u == 5L, ] - x[keys$k == 5L & keys$u == 1L, ]
    low <- x[keys$k == 1L & keys$u == 5L, ] - x[keys$k == 1L & keys$u == 1L, ]
    estimate <- regional_model(high - low,samples)
    setnames(estimate,"contrast","difference")
    list(fit = estimate, samples = data.table(sample = samples$track,group = samples$condition,
        batch = samples$batch,sex = samples$sex,high_K_U_difference = high,low_K_U_difference = low,
        interaction = high - low))
}
# Fit each three-dimensional cell, then compare extreme PC1 fifths
# with the highest H2AK119ub change at each extreme H3K36me2 level.
pc1_libraries <- function(y,samples,cells) {
    groups <- regional_groups(y,cells[, .(k,u,p)])
    values <- groups$mean * 100
    keys <- groups$key
    estimates <- observed <- list()
    test <- function(observation) {
        fit <- regional_model(observation,samples)
        setnames(fit,c("contrast","p"),c("mean","p_value"))
        fit
    }
    for (i in seq_len(nrow(keys))) {
        key <- keys[i]
        estimate <- test(values[i, ])
        estimates[[i]] <- cbind(key[, .(k,u,p = as.character(p))],estimate)
        observed[[i]] <- data.table(key,sample = samples$track,sex = samples$sex,
                 condition = samples$condition,batch = samples$batch,level = values[i, ])
    }
    for (level in c(1L,5L)) {
        high <- values[keys$k == level & keys$u == 5L & keys$p == 5L, ]
        low <- values[keys$k == level & keys$u == 5L & keys$p == 1L, ]
        estimates[[length(estimates) + 1L]] <- cbind(k = level,u = 5L,p = "5_minus_1",test(high - low))
    }
    list(fit = rbindlist(estimates), samples = rbindlist(observed))
}

context_tests <- function(d,profiles,metadata,choices,three,ranking = "clean") {
    selected <- profiles$ncg >= 10L
    for (field in bed_keys) {
        stopifnot(all(profiles[[field]][selected] == d[[field]]),all(three[[field]] == d[[field]]))
        for (choice in choices) stopifnot(all(choice[[field]] == d[[field]]))
    }
    results <- readings <- cube <- levels <- list()
    for (age in c("P12","adult")) for (label in c(dna_marks,"gst")) {
        sample <- metadata[stage == age & mark == label]
        y <- context_assay(profiles,selected,sample,ranking)
        stopifnot(ncol(y) == nrow(sample),all(is.finite(y)))
        for (spec in names(choices)) {
            fit <- corner_libraries(y,sample,choices[[spec]])
            key <- paste(spec,age,label)
            results[[key]] <- cbind(spec = spec,stage = age,mark = label,fit$fit)
            readings[[key]] <- cbind(spec = spec,stage = age,mark = label,fit$samples)
        }
        if (age == "adult") {
            fit <- pc1_libraries(y,sample,three)
            cube[[label]] <- cbind(outcome = label,fit$fit)
            levels[[label]] <- cbind(outcome = label,fit$samples)
        }
    }
    list(k36_grid_models = rbindlist(results), k36_grid_samples = rbindlist(readings),
         k36_three_library = rbindlist(cube),k36_three_samples = rbindlist(levels))
}
