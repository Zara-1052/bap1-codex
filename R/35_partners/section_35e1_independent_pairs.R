# 35_partners/section_35e1_independent_pairs.R
# Can a second distance-by-distance search recover the same preferred partners?
# Unit  one eligible triple with twofold preference in the early control maps
# Inputs  35a P13 ICE contacts and the 34f measurement grid
# Outputs  35_partners/tables/independent/{chromosome}.rds and independent_counts.tsv
# Working directory  research/R. Rscript 35_partners/section_35e1_independent_pairs.R

suppressPackageStartupMessages(library(data.table))
source("35_partners/regions.R")
out <- "35_partners/tables"
folder <- file.path(out,"independent")
dir.create(folder,showWarnings = FALSE)
d <- regional_bins()
start <- d$start %/% 25000L + 1L

# 35e1.1  Pick a separation before enumerating eligible centers -----------
# Work on the original 35a arrays. At each distance choose the larger
# mean if it reaches twice the smaller. This direct multiplication
# tests the same rule as the ratio with a 10⁻⁷ floor in 35d2.
search_distance <- function(obs,available,distance) {
    n <- nrow(obs)
    center <- seq.int(distance + 1L,n - distance)
    ok <- available[center] > 0L & available[center - distance] > 0L & available[center + distance] > 0L
    center <- center[ok]
    left <- obs[center - distance,distance]
    right <- obs[center,distance]
    keep <- is.finite(left) & is.finite(right) & left != right &
             pmax(left,right) >= 2*pmax(pmin(left,right),float32(1e-7))
    x <- center[keep]
    signed <- ifelse(right[keep] > left[keep],distance,-distance)
    data.table(center = available[x],preferred = available[x + signed],other = available[x - signed],distance)
}
# The 25 kb row is valid for the DNA analysis only if its physical
# coordinate appears in the common cohort. Preserve original row IDs.
coverage <- list()
for (ch in unique(d$chrom)) {
    rows <- which(d$chrom == ch)
    data <- read_contact("P13","ice",ch)
    valid <- integer(nrow(data$oe))
    valid[start[rows]] <- rows
    a <- data$oe[,,1L]
    b <- data$oe[,,2L]
    c <- data$oe[,,3L]
    mean_map <- float32(float32(float32(a + b) + c)/3)
    by_distance <- lapply(4:80,function(offset) search_distance(mean_map,valid,offset))
    pairs <- rbindlist(by_distance)
    stopifnot(all(d$chrom[pairs$center] == ch), all(pairs$center != pairs$preferred),
              all(d$start[pairs$preferred] + d$start[pairs$other] == 2L*d$start[pairs$center]))
    saveRDS(pairs,file.path(folder,paste0(ch,".rds")))
    coverage[[ch]] <- data.table(chrom = ch,triples = nrow(pairs),anchors = uniqueN(pairs$center))
    cat(ch,nrow(pairs),"independently selected triples\n")
}
summary <- rbindlist(coverage)
print(summary[, .(triples = sum(triples),anchors = sum(anchors))])
fwrite(summary,file.path(out,"independent_counts.tsv"),sep = "\t")
cat("Saved independent pair indices in",folder,"\n")
