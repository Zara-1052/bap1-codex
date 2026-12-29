# 35_partners/choice_effects.R
# Each chromosome is scored separately before resampling. Ranks are
# based on which neighbor has the smaller absolute difference.
source("35_partners/partner_choice.R")

# The center switches from the first DNA batch to the second while the
# partners switch in the opposite direction. Both comparisons contribute
# equal weight, with half a win for an exact tie. RNA uses disjoint groups
# of workbook columns. A missing observation rules out the whole triple.
partner_errors <- function(links,first,second) {
    center <- links$center
    selected <- ifelse(links$prefer_right,links$right,links$left)
    other <- ifelse(links$prefer_right,links$left,links$right)
    a <- abs(first[center] - second[selected])
    b <- abs(first[center] - second[other])
    c <- abs(second[center] - first[selected])
    d <- abs(second[center] - first[other])
    list(win = .5 + .25 * (sign(b - a) + sign(d - c)),
         preferred = (a + c)/2, other = (b + d)/2,
         benefit = (b + d - a - c)/2,
         # These two historical sign diagnostics use the first-center
         # orientation only. Absolute errors above use both orientations.
         same_preferred = sign(first[center]) == sign(second[selected]),
         same_other = sign(first[center]) == sign(second[other]),
         available = is.finite(a) & is.finite(b) & is.finite(c) & is.finite(d))
}
# Give every eligible center total mass one within a subset. A center
# with five qualifying distances contributes one fifth per distance.
choice_weight <- function(links,which_rows,subset) {
    index <- which(which_rows)
    center <- links$center[index]
    counts <- tabulate(center)
    reverse <- rep(FALSE,length(index))
    if (subset %in% names(alternative_direction)) {
        alternative <- links[[alternative_direction[[subset]]]][index]
        reverse <- alternative != links$prefer_right[index]
    }
    stopifnot(!anyNA(reverse))
    list(index = index,weights = 1/counts[center],reverse = reverse,anchors = sum(counts > 0L))
}

# Reversing contact direction for a control exchanges which of the same
# two partners is counted as preferred. Reuse the measured differences.
choice_totals <- function(links,comparison,opportunity) {
    i <- opportunity$index
    a <- opportunity$weights
    reverse <- opportunity$reverse
    stopifnot(all(comparison$available[i]))
    win <- comparison$win[i]
    better <- comparison$preferred[i]
    other <- comparison$other[i]
    gain <- comparison$benefit[i]
    same <- comparison$same_preferred[i]
    different <- comparison$same_other[i]
    if (any(reverse)) {
        flip <- i[reverse]
        win[reverse] <- 1 - win[reverse]
        better[reverse] <- comparison$other[flip]
        other[reverse] <- comparison$preferred[flip]
        gain[reverse] <- -gain[reverse]
        same[reverse] <- comparison$same_other[flip]
        different[reverse] <- comparison$same_preferred[flip]
    }
    data.table(triples = length(i),anchors = opportunity$anchors,wins = sum(win),
        weighted_wins = sum(a*win), sum_preferred = sum(a*better), sum_other = sum(a*other),
        sum_benefit = sum(a*gain),sum_distance = sum(a*links$distance[i]),
        same_preferred = sum(a*same),same_other = sum(a*different))
}

chromosome_choices <- function(d,sets,ch) {
    links <- sets$links
    stopifnot(all(d$chrom[links$center] == ch))
    original <- sets$keep
    exact <- copy(sets$exact)
    setnames(exact,paste0("exact_",names(exact)))
    choices <- cbind(original,exact)
    support <- lapply(names(choices),function(name) choice_weight(links,choices[[name]],name))
    names(support) <- names(choices)
    result <- list()
    for (outcome in choice_outcomes) {
        measure <- partner_errors(links,d[[paste0(outcome,"_b1")]],d[[paste0(outcome,"_b2")]])
        if (outcome != "RNA") stopifnot(all(measure$available))
        for (name in names(choices)) {
            selected <- if (outcome == "RNA") {
                choice_weight(links,choices[[name]] & measure$available,name)
            } else support[[name]]
            if (!length(selected$index)) next
            estimate <- choice_totals(links,measure,selected)
            result[[paste(name,outcome)]] <- cbind(chrom = ch,subset = name,outcome = outcome,estimate)
        }
    }
    rbindlist(result)
}

# Regenerate the 3,000 multiplicity vectors for each possible chromosome
# count. The original restarted the stream at seed 921 for every group.
# Missing chromosomes are absent from the sampling population.
summarize_choices <- function(rows,weights) {
    n <- nrow(rows)
    stopifnot(!anyDuplicated(rows$chrom),!is.unsorted(rows$chrom))
    draws <- weights[[as.character(n)]]
    anchors <- sum(rows$anchors)
    comparisons <- sum(rows$triples)
    denominator <- draws %*% rows$anchors
    low_high <- function(values) quantile((draws %*% values)/denominator,c(.025,.975),names = FALSE)
    win <- low_high(rows$weighted_wins)
    gain <- low_high(rows$sum_benefit)
    data.table(chromosomes = n,triples = comparisons,anchors,
        distance_kb = 25 * sum(rows$sum_distance)/anchors, win_fraction_unweighted = sum(rows$wins)/comparisons,
        win_fraction = sum(rows$weighted_wins)/anchors,win_low = win[1],win_high = win[2],
        mae_preferred = sum(rows$sum_preferred)/anchors,mae_other = sum(rows$sum_other)/anchors,
        mae_saved = sum(rows$sum_benefit)/anchors,mae_low = gain[1],mae_high = gain[2],
        chrom_better = sum(rows$sum_benefit > 0),same_preferred = sum(rows$same_preferred)/anchors,
        same_other = sum(rows$same_other)/anchors)
}
