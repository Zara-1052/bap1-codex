# 35_partners/partner_choice.R
# At each measured distance, choose one of two equally distant bins.
# Keep the control choices on the same rows and the exact PC1 alternatives.
source("35_partners/equal_distances.R")
choice_outcomes <- c("fraction","total","mc","hmc","residfraction","residtotal","nullfraction","nulltotal","RNA")
alternative_direction <- c(offset250kb_control = "shift_right",opposite_half_control = "opposite_right",
                           focal_over_neighbors = "excess_right")
choice_path <- function(tag,ch,folder = "35_partners/tables/choices") file.path(folder,tag,paste0(ch,".rds"))

# The historical code used single precision through this ratio. A
# contact equal to its partner is removed before applying any threshold.
contact_ratio <- function(a,b) {
    minimum <- pmax(pmin(a,b),float32(1e-7))
    float32(pmax(a,b)/minimum)
}

# Return one row per eligible triple. Center and flank IDs are one-based
# row indices into responses.rds. 'distance' is in units of 25 kb.
eligible_choices <- function(response,rows,map,group) {
    x <- response[rows]
    n <- nrow(map$oe)
    start <- x$start %/% 25000L + 1L
    stopifnot(all(map$start[start] == x$start),all(x$chrom == map$chrom))
    lookup <- integer(n)
    lookup[start] <- rows
    profile <- mean_contact(map$oe,group)
    where <- mirror_geometry(start,profile,4:80)
    measured <- where$use
    different <- measured & where$plus != where$minus
    # Enumerate genomic rows first and separation within each row.
    index <- which(t(different),arr.ind = TRUE)
    center <- start[index[,2]]
    distance <- index[,1] + 3L
    low <- center - distance
    high <- center + distance
    left <- profile[cbind(low,distance)]
    right <- profile[cbind(center,distance)]
    use_right <- right > left
    ratio <- contact_ratio(left,right)
    score <- ratio >= 2
    i <- lookup[center]
    p <- lookup[ifelse(use_right,high,low)]
    q <- lookup[ifelse(use_right,low,high)]
    stopifnot(all(i > 0),all(p > 0),all(q > 0))
    # Require strict agreement in each map separately for this sensitivity.
    consistent <- rep(TRUE,length(i))
    for (library in if (group == "ctrl") 1:3 else 4:6) {
        signal <- map$oe[, ,library]
        delta <- signal[cbind(center,distance)] - signal[cbind(low,distance)]
        consistent <- consistent & delta != 0 & (delta > 0) == use_right
    }
    # A matching compartment includes the center and both flanks.
    # Matching continuous baseline or change uses the two flanks only.
    same_sign <- function(v) sign(v[p]) == sign(v[q]) & sign(v[p]) == sign(v[i])
    similar <- function(v,limit) abs(v[p] - v[q]) < limit
    no1 <- response$domain[p] == response$domain[i]
    no2 <- response$domain[q] == response$domain[i]
    genes <- response$genes_bp
    sites <- response$ncg
    early <- same_sign(response$P13_ctrl)
    adult <- same_sign(response$adult_ctrl)
    threshold <- similar(response$adult_ub_response,5)
    keep <- data.table(all = TRUE, twofold = score, below_twofold = !score, fourfold = ratio >= 4,
        twofold_each_agrees = score & consistent, twofold_no_boundary = score & no1 & no2,
        twofold_cross_both = score & !no1 & !no2,twofold_pref_same_side = score & no1 & !no2,
        twofold_pref_crosses = score & !no1 & no2, twofold_same_early_compartment = score & early,
        twofold_same_both_compartments = score & early & adult,
        twofold_similar_baseline = score & similar(response$P13_ctrl,.15) & similar(response$adult_ctrl,.15),
        twofold_similar_shifts = score & similar(response$P13_change,.1) & similar(response$adult_change,.1) & threshold,
        twofold_noncoding = score & genes[i] == 0 & genes[p] == 0 & genes[q] == 0,
        twofold_high_coverage = score & sites[i] >= 100L & sites[p] >= 100L & sites[q] >= 100L)
    for (band in names(bands)) keep[, (paste0("twofold_",band)) := score & distance %in% bands[[band]]]

    # An exact check of the PC1 cutoffs. The source values are triplet
    # sums of integer thousandths. A gap of 0.15 means exactly 450
    # ticks, and a gap in change of 0.10 means exactly 300 ticks.
    early_exact <- same_sign(response$early_ticks)
    adult_exact <- same_sign(response$adult_ticks)
    exact <- data.table(twofold_same_early_compartment = score & early_exact,
        twofold_same_both_compartments = score & early_exact & adult_exact,
        twofold_similar_baseline = score & similar(response$early_ticks,450L) & similar(response$adult_ticks,450L),
        twofold_similar_shifts = score & similar(response$early_delta_ticks,300L) &
                               similar(response$adult_delta_ticks,300L) & threshold)

    # Shift the source of the direction without moving the three DNA
    # measurements. Missing or tied translated contacts exclude the
    # triple from both the shifted test and the paired actual comparison.
    shifted <- function(index,step) profile[cbind((index - 1L + step) %% n + 1L,distance)]
    directions <- list()
    for (label in c("offset250kb","opposite_half")) {
        movement <- if (label == "offset250kb") 10L else n %/% 2L
        a <- shifted(low,movement)
        b <- shifted(center,movement)
        observed <- score & is.finite(a) & is.finite(b) & a != b
        keep[, (paste0(label,c("_actual","_control"))) := .(observed,observed)]
        directions[[label]] <- b > a
    }
    # Focal excess compares each contact to the four nearby points on
    # its own diagonal. It does not require a twofold raw preference.
    excess <- function(index,contact) {
        total <- shifted(index,-2L)
        for (movement in c(-1L,1L,2L)) total <- float32(total + shifted(index,movement))
        level <- float32(total / 4)
        float32(float32(contact + float32(.2)) / float32(level + float32(.2)))
    }
    a <- excess(low,left)
    b <- excess(center,right)
    keep[, focal_over_neighbors := is.finite(a) & is.finite(b) &
              (a > float32(b*1.5) | b > float32(a*1.5))]
    links <- data.table(center = i, left = lookup[low],right = lookup[high],distance,prefer_right = use_right,
               shift_right = directions$offset250kb, opposite_right = directions$opposite_half,excess_right = b > a)
    stopifnot(!anyNA(keep), !anyNA(exact))
    audit <- data.table(chrom = map$chrom,centers = length(start),possible = length(measured),
        missing = sum(!measured),ties = sum(measured & !different),usable = nrow(index),
        twofold = sum(score),anchors = uniqueN(i[score]))
    list(links = links,keep = keep,exact = exact,summary = audit)
}
