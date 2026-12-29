# 35_partners/regions.R
# A map position consists of five consecutive 5 kb bins. Preserve every
# physical gap rather than concatenating the eligible positions.
source("32_promoters/promoter_profiles.R")
source("34_regional/axis_models.R")
chromosomes <- paste0("chr",1:19)
separations <- 1:80
position_fields <- c("chrom","start","end")
contact_file <- function(stage,method,ch,folder = "35_partners/tables/band25") {
    file.path(folder,paste0(stage,"_",method,"_",ch,".rds"))
}

# Return a row for each group of five 5 kb children on one chromosome.
# The matrix stores a contact at [left, distance + 1]. It has 417
# diagonals, enough for the last child of a target 2 Mb away.
average_contacts <- function(counts, weight, valid, np) {
    n <- length(weight) %/% 5L
    stopifnot(nrow(counts) == length(weight),ncol(counts) >= 405L,all(is.finite(weight)),
              all(weight[!valid] == 0))
    first <- 5L * (seq_len(n) - 1L) + 1L
    right <- outer(first,5L * separations,"+")
    support <- colSums(matrix(valid[seq_len(n*5L)],nrow = 5L))
    available <- c(support,integer(80L))
    # At each distance the reference is the number of eligible child
    # pairs, including those whose observed read count is zero.
    child_n <- matrix(available[outer(seq_len(n),separations,"+")],nrow = n)
    good <- child_n >= 4L & support >= 4L
    denominator <- child_n * support
    padded <- c(weight,numeric(405L))
    total <- matrix(0,nrow = n,ncol = length(separations))
    for (i in 0:4) for (j in 0:4) {
        columns <- 5L * separations + j - i + 1L
        block <- counts[first+i,columns,drop = FALSE]
        total <- total + block * padded[first+i] * matrix(padded[right+j],nrow = n)
    }
    rate <- total / denominator
    rate[!good] <- NA_real_
    # Calibrate each separation on this chromosome and in this sample.
    # Check the original summation order against column means in R
    # before applying the single-precision storage step.
    expected <- array_from_file(np$nanmean(np$ascontiguousarray(rate),axis = 0L))
    stopifnot(all(is.finite(expected)),all(expected > 0),
              max(abs(colMeans(rate,na.rm = TRUE) - expected)) < 1e-10)
    ratio <- sweep(rate,2L,expected,"/")

    # Directly enumerate twelve observed region pairs. NumPy supplies
    # the PCG64 indices into the same ordering by anchor then distance.
    eligible <- which(t(good),arr.ind = TRUE)
    draw <- np$random$default_rng(72601L)$choice(as.integer(nrow(eligible)),size = 12L,replace = FALSE)
    sample <- eligible[array_from_file(draw) + 1L, ,drop = FALSE]
    probes <- rbindlist(lapply(seq_len(nrow(sample)),function(i) {
        location <- sample[i,2L]
        delta <- sample[i,1L]
        low <- first[location] + 0:4
        high <- first[location+delta] + 0:4
        pairs <- expand.grid(b = high[valid[high]],a = low[valid[low]])
        values <- counts[cbind(pairs$a,pairs$b - pairs$a + 1L)] * weight[pairs$a] * weight[pairs$b]
        direct <- mean(values)/expected[delta]
        computed <- ratio[location,delta]
        stopifnot(nrow(pairs) == denominator[location,delta],abs(direct - computed) <= 1e-10 + 1e-10 * abs(computed))
        data.table(start = (location - 1L)*25000L, bp = delta*25000L, pairs = nrow(pairs),direct,computed)
    }))
    list(oe = float32(ratio), expected = expected, n = colSums(good), child_count = support, checks = probes)
}

read_contact <- function(stage,method,ch,folder = "35_partners/tables/band25") {
    item <- readRDS(contact_file(stage,method,ch,folder))
    stopifnot(item$chrom == ch,item$age == stage,item$method == method,identical(colnames(item$oe[1, , ]),contact_samples),
              all(item$start == (seq_len(dim(item$oe)[1L]) - 1L) * 25000L))
    item
}
