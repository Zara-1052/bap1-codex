# 66_noncg/section_66j2_focal_contrasts.R
# Does GST change more at a changing CAC than at nearby bins or other contexts?
# Unit  a directional site profile within one mouse pair over all autosomes
# Inputs  66j1 measured sums, counts and weights per chromosome
# Outputs  66_noncg/tables/{position_pair_profiles.tsv.gz,position_average.tsv.gz,
#          position_local_difference.tsv,position_omissions.rds}
# Working directory  research/R. Rscript 66_noncg/section_66j2_focal_contrasts.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables"
autosomes <- paste0("chr",1:19)
data <- lapply(autosomes,function(ch) readRDS(file.path("66_noncg/position",paste0(ch,".rds"))))
observed <- rbindlist(lapply(data,"[[","sums"))
counts <- rbindlist(lapply(data,"[[","support"))
write_precise(counts,file.path(out,"position_counts.tsv"))
identity <- c("method","signal","distance","context","local","contrast")
per_pair <- c(identity,"comparison")

# 66j2.1  Compare the positive and negative changes within each mouse pair
# Preserve the two within-genotype controls separately, then also report
# the subset of CH sites with no CpG touching their 401 bp neighborhood.
overall <- copy(observed)
overall[,local := "all"]
d <- rbind(overall,observed[local == "noCG401"])
d[, contrast := fcase(comparison == "01","ctrl", comparison == "23","mut",default = "genotype")]
sums <- d[,.(n = sum(n),mass = sum(mass),weighted_signal = sum(weighted_signal)),
             by = c(per_pair,"chr","sign")]
print(sums[chr == "chr1" & method == "emseq" & comparison == "02" & signal == "adult_gst" &
             distance == 0 & context == "CAC" & local == "all"])

# 66j2.2  Omit one chromosome's weight and signal before dividing
# The fully pooled levels are retained for interpreting their difference.
wide <- dcast(sums,method + signal + distance + context + local + contrast + comparison + sign ~ chr,
                   value.var = c("mass","weighted_signal","n"),fill = 0)
columns <- function(label) as.matrix(wide[,paste0(label,"_",autosomes),with = FALSE])
mass <- columns("mass")
amount <- columns("weighted_signal")
size <- columns("n")
total <- rowSums(mass)
value <- rowSums(amount)
levels <- cbind(est = value / total,(value - amount) / (total - mass))
colnames(levels) <- c("est",autosomes)
stopifnot(all(is.finite(levels)))
pos <- which(wide$sign == "positive")
neg <- which(wide$sign == "negative")
stopifnot(identical(wide[pos,..per_pair],wide[neg,..per_pair]))
pair <- cbind(wide[pos,..per_pair],as.data.table(levels[pos,] - levels[neg,]))
pair[, `:=`(n_positive = rowSums(size)[pos], n_negative = rowSums(size)[neg],
             mass_positive = total[pos],mass_negative = total[neg],
             positive_avg = levels[pos,1],negative_avg = levels[neg,1])]
write_precise(pair[,setdiff(names(pair),autosomes),with = FALSE],file.path(out,"position_pair_profiles.tsv.gz"))

# 66j2.3  Four cross-genotype estimates receive equal weight. Reusing
# each mouse in two contrasts does not create independent samples.
effects <- c("est",autosomes)
profile <- pair[,lapply(.SD,mean),by = identity,.SDcols = effects]
genomic_interval <- function(d) {
    values <- as.matrix(d[,..autosomes])
    se <- sqrt(18 * rowMeans((values - rowMeans(values))^2))
    x <- d[,setdiff(names(d),autosomes),with = FALSE]
    x[, `:=`(jack_chr_se = se,jack_low = est - 1.96 * se,jack_high = est + 1.96 * se,
              min_leave_chr = matrixStats::rowMins(values),max_leave_chr = matrixStats::rowMaxs(values))]
}
average <- genomic_interval(profile)
write_precise(average,file.path(out,"position_average.tsv.gz"))

# 66j2.4  Subtract the profile further away before comparing two motifs
# The original focal contrast compares 0–100 bp with four positions
# at 500–1,000 bp. The other definitions vary the width or the baseline.
zones <- list(bin = list(0,c(500,1000)),focal = list(c(0,50,100),c(500,600,750,1000)),
              narrow = list(c(0,50),c(150,200,250)),broad = list(c(0,50,100),c(5000,7500,10000)))
region_key <- setdiff(identity,"distance")
motif_key <- setdiff(region_key,"context")
subtract <- function(a,b,keys) {
    setorderv(a,keys)
    setorderv(b,keys)
    stopifnot(identical(a[,..keys],b[,..keys]))
    cbind(a[,..keys],as.data.table(as.matrix(a[,..effects]) - as.matrix(b[,..effects])))
}
nearby <- function(distances) profile[distance %in% distances,lapply(.SD,mean),by = region_key,.SDcols = effects]
comparisons <- list()
for (name in names(zones)) {
    window <- zones[[name]]
    center <- nearby(window[[1]])
    edge <- nearby(window[[2]])
    difference <- subtract(center,edge,region_key)
    contrasts <- list(original = difference)
    for (alternative in c("CTC","CAT","CAA","CAG","CC")) {
        compared <- subtract(difference[context == "CAC"],difference[context == alternative],motif_key)
        compared[, context := paste0("CAC_minus_",alternative)]
        contrasts[[alternative]] <- compared
    }
    comparisons[[name]] <- rbindlist(contrasts,use.names = TRUE)
}
local <- rbindlist(comparisons,idcol = "measure")
summaries <- genomic_interval(local)
print(summaries[measure == "focal" & contrast == "genotype" & signal == "adult_gst" & local == "all"])
write_precise(summaries,file.path(out,"position_local_difference.tsv"))
saveRDS(list(pair = pair,profile = profile,local = local),file.path(out,"position_omissions.rds"))
cat("Saved",nrow(average),"profiles and",nrow(summaries),"center comparisons in",out,"\n")
