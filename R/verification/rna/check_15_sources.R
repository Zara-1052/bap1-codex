# From research/R in mariner_env run   Rscript verification/rna/check_15_sources.R
# Independent reconstruction of reviews/cell_identity/check.py and
# investigations/cell_identity/verify.py from source BigWigs and RNA tables.
suppressPackageStartupMessages(library(dplyr))
source("verification/rna/check_table.R")
source("shared/formats.R")
results <- "15_cell_identity/tables"
out <- "verification/rna/eomes"
dir.create(out,recursive = TRUE,showWarnings = FALSE)
ref <- "../reviews/cell_identity"
read_table <- function(file) read.delim(file.path(results,file),quote = "",check.names = FALSE,na.strings = c("","NA"))

# 1. Verify independent molecule totals, detections and the per-cell subset.
umi <- read_table("cluster_umi.tsv.gz")
det <- read_table("cluster_det.tsv.gz")
groups <- read_table("kozareva_groups.tsv") %>% group_by(cluster) %>%
  summarise(n = sum(n_nuclei),umi = sum(umi),.groups = "drop")
eomes <- data.frame(index = names(umi)[-1],total = as.numeric(umi[umi$gene == "Eomes",-1]),
                    detected = as.numeric(det[det$gene == "Eomes",-1])) %>%
  left_join(groups,by = c("index" = "cluster"),relationship = "one-to-one") %>%
  mutate(fraction_of_Eomes = total / sum(total), CPM = total / umi * 1e6)
stopifnot(!anyNA(eomes),all(eomes$total >= eomes$detected))
co <- read_table("codetection.tsv")
for (label in c("Granule","UBC")) {
  m <- filter(co,label == .env$label)
  x <- filter(eomes,index == label)
  stopifnot(sum(m$eomes) == x$total,sum(m$n) == x$n,sum(m$n[m$positive]) == x$detected)
}
print(filter(eomes,index %in% c("Granule","UBC")))
cat("Composition-only lower limit",log2(1-eomes$fraction_of_Eomes[eomes$index == "UBC"]),"\n")
readr::write_tsv(eomes,file.path(out,"rna_sources.tsv"),num_threads = 1)
counts <- read_table("adult_features.tsv")
totals <- counts %>% group_by(condition) %>%
  summarise(across(c(sense,spliced,CDS,outside_antisense),sum),.groups = "drop")
print(totals)
stopifnot(all(totals$spliced == c(392,158)))
sepp <- filter(read_table("sepp_umi.tsv.gz"),symbol == "Eomes")
meta <- read_table("sepp_groups.tsv")
focus <- filter(read_table("sepp_focus.tsv"),symbol == "Eomes")
for (age in unique(meta$stage)) {
  samples <- meta$sample[meta$stage == age]
  stopifnot(sum(unlist(sepp[samples])) == focus$total[focus$stage == age])
}

# 2. Recover each marker slope from residualized genotype.
samples <- read_table("scores.tsv.gz")
effects <- read_table("effects.tsv")
residuals <- lapply(seq_len(nrow(effects)),function(i) {
  row <- effects[i, ]
  m <- samples[samples$stage == row$stage & samples$panel == row$panel, ]
  mutant <- as.numeric(m$condition == "mut")
  if (row$adjust) {
    nuisance <- if (row$stage == "p12") model.matrix(~sex + factor(age_days),m) else model.matrix(~stratum,m)
    mutant <- lm.fit(nuisance,mutant)$residuals
  }
  coefficient <- cov(mutant,m$score) / var(mutant)
  data.frame(row[c("stage","panel","adjust")],coefficient,reported = row$delta,
             difference = coefficient-row$delta)
})
residuals <- bind_rows(residuals)
stopifnot(max(abs(residuals$difference)) < 1e-7)
readr::write_tsv(residuals,file.path(out,"residualized.tsv"),num_threads = 1)
cat("Residualized genotype",nrow(residuals),"effects, max error",max(abs(residuals$difference)),"\n")

# 3. Read exact single-base BigWig intervals covering the six local windows.
sites <- read_table("cg_local_samples.tsv")
regions <- distinct(filter(sites,is.finite(start)),region,start,end,ncg)
library_key <- as.data.frame(readRDS("01_measurements/tables/library_qc.rds"))
track_paths <- file.path("/data2/codex/repos",as.vector(t(as.matrix(library_key[c("mc","hmc")]))))
left <- min(regions$start)
right <- max(regions$end)
query <- do.call(cbind,lapply(track_paths,function(path) {
  x <- read_bigwig(path,"chr9",left,right)
  stopifnot(all(x$end == x$start + 1L),!anyDuplicated(x$start))
  values <- rep(NA_real_,right-left)
  values[x$start-left+1L] <- x$value
  values
}))
summaries <- list()
for (i in seq_len(nrow(regions))) {
  m <- regions[i, ]
  region <- query[seq.int(m$start-left+1L,m$end-left), ]
  measured <- region[complete.cases(region), ]
  stopifnot(nrow(measured) == m$ncg)
  estimates <- matrix(colMeans(measured)*100,ncol = 2,byrow = TRUE)
  summaries[[m$region]] <- cbind(mc = estimates[,1],hmc = estimates[,2],total = rowSums(estimates))
}
for (label in c("upstream","downstream_nonoverlap")) {
  summaries[[paste0(label,"_minus_interior")]] <- summaries[[label]] - summaries$interior
}
sites$original_bw <- vapply(seq_len(nrow(sites)), function(i) {
  summaries[[sites$region[i]]][match(sites$sample_id[i],library_key$sample_id),sites$mark[i]]
}, numeric(1))
error <- abs(sites$value-sites$original_bw)
stopifnot(all(error < 1e-5 + 2e-6*abs(sites$original_bw)))
cat("DNA values",nrow(sites),"max error",max(error),"percentage points\n")
readr::write_tsv(sites,file.path(out,"dna.tsv.gz"),na = "",num_threads = 1)

# 4. Weight the signal of every promoter track by overlapping bases.
chromatin <- bind_rows(filter(read_table("locus_libraries.tsv.gz"),region == "promoter"),
                       filter(read_table("ring_libraries.tsv"),region == "promoter")) %>%
  distinct(track,start,end,.keep_all = TRUE)
manifest <- read.delim("02_chromatin_signals/tables/chromatin_tracks.tsv")
chromatin$exact <- vapply(seq_len(nrow(chromatin)),function(i) {
  x <- chromatin[i, ]
  path <- manifest$path[match(x$track,manifest$track)]
  signal <- read_bigwig(path,"chr9",x$start,x$end)
  width <- pmin(signal$end,x$end)-pmax(signal$start,x$start)
  sum(width * signal$value) / sum(width)
},numeric(1))
error <- abs(chromatin$exact - chromatin$signal)
stopifnot(all(error < 1e-5 + 1e-6*abs(chromatin$signal)))
cat("Chromatin values",nrow(chromatin),"max absolute error",max(error),"\n")
raw <- chromatin %>% group_by(stage,mark) %>%
  summarise(log_change = mean(log2(exact[condition == "mut"])) - mean(log2(exact[condition == "ctrl"])),.groups = "drop")
print(raw)
readr::write_tsv(raw,file.path(out,"log_shifts.tsv"),num_threads = 1)
readr::write_tsv(select(chromatin,track,stage,mark,condition,start,end,signal,exact),
                 file.path(out,"promoter.tsv"),num_threads = 1)
files <- c("rna_sources.tsv","dna.tsv.gz","promoter.tsv")
checks <- lapply(files,function(file) compare_sheet(file.path(out,file),file.path(ref,file),file,
            atol = 1e-12,rtol = 5.01e-10))
write_checks(do.call(rbind,checks),"verification/rna/15_sources.tsv")
