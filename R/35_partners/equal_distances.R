# 35_partners/equal_distances.R
# Construct an equal-distance baseline and three departures from it.
source("35_partners/regions.R")
bands <- list("100_200" = 4:8,"225_500" = 9:20,"525_1000" = 21:40,"1025_2000" = 41:80)
panels <- data.table(age = c("P13","P13","adult","adult","P13"),
            method = c(rep("ice",4L),"raw"), group = c("ctrl","mut","ctrl","mut","ctrl"))
panels[, tag := paste(age,method,group,sep = "_")]
measurements <- c(eH = "P12_me3_response",eU = "P12_ub_response",eA = "P12_ac_response",
    cH = "P12_me3_meanrank",cU = "P12_ub_meanrank",cA = "P12_ac_meanrank",
    eP = "P13_change",cP = "P13_meanpc",eT = "P12_total_response",eF = "P12_fraction_response",
    cT = "P12_total_pooled",cF = "P12_fraction_pooled",aP = pc_change,aU = ub_change,aK = k36_change,
    aAc = "adult_ac_response",aATAC = "adult_atac_response",total1 = "adult_total_batch1",
    total2 = "adult_total_batch2",fraction1 = "adult_fraction_batch1",fraction2 = "adult_fraction_batch2")
# Distances in names are kb. Within a matrix they are offsets of 25 kb.
# The measured ratios have single precision. Preserve that arithmetic
# through the library mean and the preference before combining with DNA.
mean_contact <- function(tracks,group) {
    selected <- switch(group,ctrl = 1:3,mut = 4:6,all = 1:6)
    stopifnot(length(selected) > 0L)
    total <- tracks[, ,selected[1]]
    for (i in selected[-1]) total <- float32(total + tracks[, ,i])
    float32(total / length(selected))
}
preference <- function(right,left) {
    difference <- float32(right - left)
    mass <- float32(float32(right + left) + float32(.2))
    float32(difference / mass)
}

# 'start' is the one-based matrix row of a 25 kb genomic bin. Never
# compress gaps by treating the rows of the eligible cohort as genomic
# neighbors. Only translated contact origins wrap around the chromosome.
mirror_geometry <- function(start,score,offsets) {
    n <- nrow(score)
    eligible <- logical(n)
    eligible[start] <- TRUE
    low <- outer(start,offsets,"-")
    high <- outer(start,offsets,"+")
    left <- pmax(low,1L)
    right <- pmin(high,n)
    columns <- (offsets - 1L)*n
    index <- function(row) sweep(row,2L,columns,"+")
    plus <- score[start,offsets,drop = FALSE]
    minus <- matrix(score[index(left)],length(start))
    use <- low >= 1L & high <= n & eligible[left] & eligible[right] &
           is.finite(plus) & is.finite(minus)
    # An observed tie gives no direction but still enters the baseline.
    count <- rowSums(use)
    actual <- preference(plus,minus)
    actual[!use] <- 0
    level <- float32(plus + minus) / 2
    level[!use] <- 0
    shift_origin <- function(steps) {
        next_row <- (start - 1L + steps) %% n + 1L
        next_left <- (outer(next_row,offsets,"-") - 1L) %% n + 1L
        remote <- score[next_row,offsets,drop = FALSE]
        other <- matrix(score[index(next_left)],length(start))
        contrast <- preference(remote,other)
        contrast[!use | !is.finite(remote) | !is.finite(other)] <- 0
        contrast
    }
    list(left = left, right = right,use = use, count = count,denominator = pmax(count,1L),
         plus = plus,minus = minus, level = level, actual = actual,
         shift = shift_origin(10L), null = shift_origin(n %/% 2L))
}

# Preserve the sum over the contiguous separation axis. Several
# downstream checks test ranks and are sensitive to numerical ties.
ordered_sum <- function(x,np,single = FALSE) {
    type <- if (single) "float32" else "float64"
    array_from_file(np$sum(np$ascontiguousarray(x,dtype = type),axis = 1L))
}
direction_terms <- function(value,geometry,np) {
    n <- length(geometry$count)
    low <- matrix(value[geometry$left],nrow = n)
    high <- matrix(value[geometry$right],nrow = n)
    half_difference <- (high - low)/2
    # Multiplying the half-difference by the direction adds just the
    # excess over equal weights. Missing translated directions count
    # as zero preference on the original set of eligible distances.
    list(eq = ordered_sum((low + high)/2 * geometry$use,np) / geometry$denominator,
         contact = ordered_sum(half_difference * geometry$actual,np) / geometry$denominator,
         shift = ordered_sum(half_difference * geometry$shift,np) / geometry$denominator,
         null = ordered_sum(half_difference * geometry$null,np) / geometry$denominator)
}

# Direct check at a complete center. Add 0.1 to the observed/expected
# value on each side before dividing by the sum of both contacts.
scalar_check <- function(sample,value,geometry,computed) {
    low <- value[geometry$left[sample, ]]
    high <- value[geometry$right[sample, ]]
    lc <- float32(geometry$minus[sample, ] + float32(.1))
    hc <- float32(geometry$plus[sample, ] + float32(.1))
    direct <- mean((low * lc + high * hc) / float32(lc + hc))
    assembled <- computed$eq[sample] + computed$contact[sample]
    stopifnot(abs(direct - assembled) <= 1e-5 + 1e-5 * abs(assembled))
    data.table(direct,assembled)
}
