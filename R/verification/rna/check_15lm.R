# From research/R run   Rscript verification/rna/check_15lm.R
library(dplyr)
out <- "15_cell_identity/tables"
ref <- "../investigations/cell_identity/results"
original <- function(file) read.delim(file.path(ref,file),check.names = FALSE,quote = "",na.strings = c("","NA"))
observed <- function(name) read.delim(file.path(out,paste0("plot_",name,".tsv")))
equal <- function(a,b) stopifnot(length(a) == length(b),all(is.na(a) == is.na(b)),
                                 all(abs(a-b) <= 1e-12 + 5.01e-10 * abs(b),na.rm = TRUE))
atlas <- original("cluster_umi.tsv.gz")
bar <- observed("umi_shares")
a <- atlas[match(bar$gene,atlas$gene), ]
stopifnot(all(bar$total == rowSums(a[-1])))
equal(bar$Granule,100*a$Granule/bar$total)
equal(bar$UBC,100*a$UBC/bar$total)
groups <- original("by_mouse_region.tsv")
points <- observed("regions")
stopifnot(identical(points$mouse,groups$mouse),identical(points$region,groups$region))
equal(points$ubc_freq,groups$ubc_freq)
equal(points$g_cpm,groups$g_cpm)
rna <- subset(original("scores.tsv.gz"),panel == "Eomes")
animals <- observed("eomes_animals")
stopifnot(identical(animals$index,rna$index))
equal(animals$score,rna$score)
estimates <- subset(original("effects.tsv"),as.logical(adjust))
markers <- subset(original("strong_effects.tsv"),group == "six" & method == "sum" & contrast == "panel")
markers$panel <- "six"
reference <- bind_rows(estimates,markers)
data <- observed("eomes_vs_markers")
stage <- ifelse(data$stage == "P12","p12","adult")
idx <- match(paste(data$panel,stage),paste(reference$panel,reference$stage))
stopifnot(!anyNA(idx),length(idx) == 8L)
for (name in c("delta","lo","hi")) equal(data[[name]],reference[[name]][idx])

chromatin <- original("locus_libraries.tsv.gz")
dna <- original("locus_dna.tsv.gz")
body <- subset(original("locus_effects.tsv"),region == "body" & scale == "percentage_points")
promoter <- subset(chromatin,region == "promoter" & scale == "log2")
body_rows <- subset(dna,region == "body" & mark != "total")
equal(observed("promoter_signal")$signal,promoter$signal)
equal(observed("body_modification")$signal,body_rows$value)
for (name in c("delta","lo","hi")) equal(observed("body_contrasts")[[name]],body[[name]])

# Compare each visible library value and each group mean at every 1 kb bin.
marks <- c(ac = "H3K27ac",me3 = "H3K27me3",ub = "H2AK119ub",ring = "RING1B",
           mc = "5mCG (%)",hmc = "5hmCG (%)")
values <- bind_rows(
  bind_rows(chromatin,original("ring_libraries.tsv")) %>%
    transmute(region,start,stage,mark,condition,track,y = signal),
  dna %>% transmute(region,start,stage,mark,condition = ifelse(condition == "control","ctrl","mut"),
                    track = sample_id,y = value)) %>%
  filter(region == "tile",start >= 118460000,start < 118496000,mark %in% names(marks)) %>%
  mutate(mark = unname(marks[mark]))
all <- observed("tracks")
key <- function(d) with(d,paste(start,stage,condition,track,mark))
idx <- match(key(values),key(all))
stopifnot(nrow(values) == sum(!is.na(all$y)),!anyDuplicated(idx),!anyNA(idx))
equal(all$y[idx],values$y)
means <- observed("tracks_means")
stopifnot(!any(means$mark == "RING1B" & means$stage == "P12"))
key2 <- function(d) with(d,paste(start,stage,condition,mark))
expectation <- aggregate(y ~ start + stage + condition + mark,all,mean)
equal(means$signal,expectation$y[match(key2(means),key2(expectation))])
cat(nrow(values),"track values,",nrow(means),"group means and marker and locus panels verified\n")
