# 78_cortical_tet/section_78d_chip_identity.R
# Do processed numbers correspond to the same raw chip positions?
# Unit: a raw and processed profile in the same chemical treatment.
# Inputs: 78b processed betas and 78c scanner design and intensities.
# Outputs: 78_cortical_tet/{historical,documented}/array_design.tsv,
# array_label_check.tsv.gz, raw_matches.tsv, array_correspondence.tsv,
# first_chip_split.tsv and eligible_samples.tsv
# Working directory: research/R
# Rscript 78_cortical_tet/section_78d_chip_identity.R

suppressPackageStartupMessages(library(dplyr))
source("78_cortical_tet/array_inputs.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
intensities <- readRDS(file.path(array_tables,"intensities.rds"))
addresses <- read.delim(file.path(array_tables,"scanner_addresses.tsv.gz"))
chip <- read.delim(file.path(array_tables,"scanner_design.tsv"),colClasses=c(chip="character"))
minimum_r <- .8
np <- reticulate::import("numpy",convert=FALSE)

# 1. Compare the pattern across common type II probes. Use the
# raw fraction Green / (Green + Red + 1), solely to check identity.
# A shared probe baseline and a sample-wide shift can obscure it.
# Center across arrays at each probe, then across probes per array.
# The processed measurements used single precision. NumPy supplies
# its numerical reduction on one contiguous array of residuals only.
mean_single <- function(v) {
  sum32 <- reticulate::py_to_r(np$sum(np$array(v,dtype="float32"))$item())
  float32(sum32/length(v))
}
center_beta <- function(beta) {
  total <- Reduce(function(a,b) float32(a+b),as.data.frame(beta))
  probe_mean <- float32(total/ncol(beta))
  residual <- float32(beta-probe_mean)
  array_mean <- vapply(as.data.frame(residual),mean_single,0.0)
  float32(sweep(residual,2,array_mean,"-"))
}
identity_table <- function(tags,observed,betas) {
  green <- observed[,paste0(tags,"_Grn"),drop=FALSE]
  red <- observed[,paste0(tags,"_Red"),drop=FALSE]
  raw <- green/(green+red+1)
  raw <- raw-rowMeans(raw)
  raw <- sweep(raw,2,colMeans(raw),"-")
  processed <- center_beta(as.matrix(betas[tags]))
  agreement <- cor(raw,processed,method="pearson")
  data.frame(raw=rep(tags,each=length(tags)),processed=rep(tags,length(tags)),
             centered_r=as.vector(t(agreement)))
}

# 2. A strong match in another specimen of the same genotype
# suggests a numbering change. Keep the processed genotype in all
# analyses. A weak match does not license guessing a new identity.
for (version in c("historical","documented")) {
  folder <- array_path(version)
  x <- array_probes(version)
  chosen <- x[x$type=="II", ]
  observed <- intensities[addresses[[version]], ,drop=FALSE]
  stopifnot(identical(chosen$Probe_ID,addresses$Probe_ID[addresses[[version]]]))
  design <- chip
  design$mean <- vapply(chosen[chip$tag],mean_single,0.0)
  bs <- identity_table(chip$tag[chip$assay=="BS"],observed,chosen)
  bace <- identity_table(chip$tag[chip$assay=="bACE"],observed,chosen)
  pairs <- bind_rows(bs,bace)
  raw_top <- pairs %>% group_by(raw) %>% slice_max(centered_r,n=1,with_ties=FALSE) %>% ungroup()
  print(table(sub("^.*_","",raw_top$raw),same=raw_top$raw==raw_top$processed))
  preferred <- pairs %>% group_by(processed) %>% slice_max(centered_r,n=1,with_ties=FALSE) %>%
           ungroup() %>% mutate(corroborated=centered_r>minimum_r)
  print(filter(preferred,!corroborated | raw!=processed))
  write_precise(design,file.path(folder,"array_design.tsv"))
  write_precise(pairs,file.path(folder,"array_label_check.tsv.gz"))
  write_precise(raw_top,file.path(folder,"raw_matches.tsv"))

  # 3. The original proposed split used processed samples 1–4 vs
  # 5–8, omitting HxD6 for lack of a strong match. Inspect *all*
  # chip IDs in both halves before using them as independent tests.
  labels <- preferred %>% left_join(select(chip,tag,chip,position),
                  by=c("raw"="tag"),relationship="many-to-one") %>%
     mutate(tag=raw,half=as.integer(as.integer(sub(".*([1-8])_.*","\\1",processed))>4L))
  unknown <- filter(labels,!corroborated)
  stopifnot(setequal(unknown$processed,c("Hxd6_BS","Hxd6_bACE")))
  initial <- filter(labels,corroborated)
  genotype <- function(x) sub("[1-8]_.*","",x)
  stopifnot(!anyDuplicated(initial$raw),all(genotype(initial$raw)==genotype(initial$processed)))
  overlap <- intersect(initial$chip[initial$half==0L],initial$chip[initial$half==1L])
  initial$shared_chip <- initial$chip %in% overlap
  print(filter(initial,shared_chip))
  write_precise(initial,file.path(folder,"first_chip_split.tsv"))

  # 4. Remove both HxD8 treatments, the connection to the KO1–4
  # chips. Compare observations on distinct chips across the two
  # halves. KO and WT remain confounded with chip within a half.
  membership <- labels %>% mutate(reason=case_when(!corroborated~"weak match",
            startsWith(processed,"Hxd8_")~"shared chip",TRUE~"included"))
  link <- membership %>% filter(reason=="included") %>%
            select(raw,processed,centered_r,corroborated,tag,chip,position,half)
  remaining <- intersect(link$chip[link$half==0L],link$chip[link$half==1L])
  if (length(remaining)) {print(filter(link,chip %in% remaining));stop("Shared chip across groups")}
  print(table(genotype(link$processed),link$half))
  write_precise(membership,file.path(folder,"eligible_samples.tsv"))
  write_precise(link,file.path(folder,"array_correspondence.tsv"))
  cat(nrow(link),"processed profiles for the disjoint split in",folder,"\n")
}
