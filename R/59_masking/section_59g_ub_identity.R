# 59_masking/section_59g_ub_identity.R
# Does each numbered adult H2AK119ub fragment set identify its expected signal track?
# Unit: a retained library and a normalized track in the same genotype.
# Inputs: 59e lab-reference counts, 45 near signals and the 45ae full panel.
# Outputs: 59_masking/tables/read_identity.tsv, track_order.tsv and identity_inputs.rds
# Working directory: research/R
# Rscript 59_masking/section_59g_ub_identity.R

suppressPackageStartupMessages(library(dplyr))
source("59_masking/fragment_positions.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
roster <- selected_pairs("ub_6","lab")
folder <- "45_acquisition/covariates"
panel <- readRDS("45_acquisition/tables/full_panel.rds")
rules <- c("unique","q30")

# 1. Use the numerical replicate suffix of each label. Accessions
# do not encode the ordering of the normalized track columns.
roster$track <- paste0("adult_ub_",ifelse(roster$condition=="control","ctrl","mut"),
                       "_all_",substr(roster$label,nchar(roster$label),nchar(roster$label)))
print(roster[c("run","label","track","age","sex")])
stopifnot(!anyDuplicated(roster$track))
write_precise(roster[c("run","label","track","condition","age","sex","day")],
                 file.path(mask_tables,"track_order.tsv"))

# 2. Rebuild the control mean and mutant difference from the 1 kb
# signals before using the smaller, replicate-specific deviations.
tracks <- vapply(roster$track,function(name)
        readRDS(file.path(folder,paste0(name,".rds")))[,"near"],numeric(nrow(panel)))
log_signal <- log2(tracks+1)
ctrl <- rowMeans(log_signal[,1:6])
mut <- rowMeans(log_signal[,7:12])
stopifnot(max(abs(ctrl-panel$ub_c))<1e-7,max(abs(mut-ctrl-panel$ub_d))<1e-7)
reads <- lapply(seq_len(nrow(roster)),function(i)
          fragment_counts(roster[i, ])$frame[,"near",rules])
names(reads) <- roster$run
saveRDS(list(tracks=tracks,counts=reads),file.path(mask_tables,"identity_inputs.rds"))

# 3. Scale each sample by its mean. Within a genotype remove the
# average log signal at each genomic window. Compare every possible
# pair, keeping the expected and best-correlated assignments separate.
centered <- function(x) {
  transformed <- log1p(sweep(x,2L,colMeans(x),"/"))
  transformed-rowMeans(transformed)
}
out <- list()
for (rule in rules) {
  counts <- vapply(reads,function(x) x[,rule],numeric(nrow(panel)))
  for (group in c("control","mutant")) {
    i <- which(roster$condition==group)
    r <- cor(centered(counts[,i]),centered(tracks[,i]))
    best <- max.col(r,ties.method="first")
    for (j in seq_along(i)) {
      sample <- roster[i[j], ]
      out[[paste(rule,group,j)]] <- data.frame(method=rule,sample=sample$run,label=sample$label,
        track=roster$track[i],expected=j==seq_along(i),correlation=unname(r[j, ]),
        best=seq_along(i)==best[j])
    }
  }
}
identity <- bind_rows(out)
print(filter(identity,best))
write_precise(identity,file.path(mask_tables,"read_identity.tsv"))
cat(sum(identity$best & identity$expected),"expected best matches in",mask_tables,"\n")
