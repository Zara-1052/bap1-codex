# 19_long_genes/section_19m_rna_components.R
# Do unspliced RNA, splice junctions and exon estimates change together?
# Unit    One long gene across RNA, DNA and chromatin measurements
# Inputs  17b/f/g introns and junctions, 10d/e RNA and 19b/e long-gene estimates
# Outputs 19_long_genes/tables/component_{inputs,genes,calls,directions}*
# From research/R in cleave run   Rscript 19_long_genes/section_19m_rna_components.R

suppressPackageStartupMessages(library(dplyr))
source("19_long_genes/regions.R")
source("19_long_genes/component_statistics.R")
out <- "19_long_genes/tables"
introns <- "17_introns/tables"
rna <- "10_rna/tables"
lab <- read_long(file.path(rna,"public_rnaseq_biology.tsv")) %>% filter(stage == "adult") %>%
  arrange(condition,public_name)
names <- lab$public_name
ctrl <- 1:7
mut <- 8:14
stopifnot(all(lab$condition[ctrl] == "ctrl"),all(lab$condition[mut] == "mut"))
for (field in c("age_days","sex","birth_date","collection_date")) stopifnot(all(lab[[field]][ctrl] == lab[[field]][mut]))
sf <- read_long(file.path(rna,"adult_te_size_factors.tsv"))
size <- sf$size_factor[match(names,sf$sample)]
long <- read_long(file.path(out,"lab100_genes.tsv.gz"))
gradient <- read_long(file.path(introns,"gradient_genes.tsv.gz")) %>% filter(eligible,measured)
genes <- long[match(gradient$gene_id,long$gene_id), ]
for (field in c("gid","panel","chrom","start","end","strand")) stopifnot(identical(genes[[field]],gradient[[field]]))
stopifnot(all(genes$main),!anyDuplicated(genes$gid))

# 19m.1  Keep each measurement on the same genes and same animal order
# A missing TE assignment stays unavailable. An unreported junction has
# zero observations in the STAR list. A universal junction belongs to
# every annotated transcript of that gene.
aggregate_introns <- function(file) {
  x <- read_long(file.path(introns,file))
  rowsum(as.matrix(x[c(names,"length")]),x$gid)[genes$gid, ]
}
total <- aggregate_introns("intron_pairs_sense.tsv.gz")
plain <- aggregate_introns("intron_pairs_no_clip_or_insertion.tsv.gz")
junc <- read_long(file.path(introns,"junction_counts.tsv.gz"))
take <- function(rows) rows[match(genes$gene_id,rows$gene_id), ]
all_junctions <- take(filter(junc,rule == "all"))
universal <- take(filter(junc,rule == "universal"))
stopifnot(all(all_junctions[c(names,"n_junctions")] >= universal[c(names,"n_junctions")]))
te <- take(read_long(file.path(rna,"adult_te_genes.tsv")))
salmon <- take(read_long(file.path(rna,"salmon_adult_adjusted_normalized_counts.tsv")))
raw <- list(intron = total[,names],junction = as.matrix(all_junctions[names]),
            exon = as.matrix(te[paste0("raw_",names)]),salmon = as.matrix(salmon[lab$accession]),
            universal = as.matrix(universal[names]),plain = plain[,names])
stopifnot(all(rowSums(is.na(raw$exon)) == 14L*is.na(genes$adult_TE_diff)))
print(data.frame(sample = names,intronic = raw$intron[1, ],junction = raw$junction[1, ],
                 exon = raw$exon[1, ],Salmon = raw$salmon[1, ]))

# 19m.2  Add the offset on the historical scale of each assay
# Intronic counts use the half-fragment offset before depth correction.
# The other measures use a half-unit offset on normalized abundance.
response <- averages <- matched <- list()
for (key in names(raw)) {
  counts <- raw[[key]]
  normalized <- if (key == "salmon") counts else sweep(counts,2,size,"/")
  score <- if (key %in% c("intron","plain")) log2(sweep(counts+.5,2,size,"/")) else log2(normalized+.5)
  change <- score[,mut]-score[,ctrl]
  response[[key]] <- change
  averages[[paste0("mean_",key)]] <- log2(rowMeans(normalized)+.5)
  for (i in 1:7) matched[[paste0(key,"_pair",i)]] <- change[,i]
  matched[[paste0(key,"_mean_count")]] <- rowMeans(counts)
  matched[[paste0(key,"_change")]] <- rowMeans(change)
}
stopifnot(max(abs(matched$intron_change-gradient$intronic_total)) < 1e-7,
          max(abs(matched$exon_change-genes$adult_TE_diff),na.rm = TRUE) < 1e-7,
          max(abs(matched$salmon_change-genes$adult_exons_diff)) < 1e-7)

# 19m.3  The four DNA comparisons are sex and batch matched pools
# Pairing only occurs within an assay. For chromatin and contacts retain
# the estimated gene shifts from 19e without assigning them to RNA mice.
intervals <- read_long(file.path(out,"intervals.tsv.gz"))
intervals <- intervals[match(genes$gid,intervals$gid), ]
assays <- read_long(file.path(out,"lab100_assays.tsv"))
dna <- strsplit(assays$samples[assays$k == "adult_share"],",",fixed = TRUE)[[1]]
stopifnot(identical(sub("ctrl","mut",dna[1:4]),dna[5:8]))
h <- as.matrix(intervals[paste0(dna,"_hmc")])
m <- as.matrix(intervals[paste0(dna,"_mc")])
signals <- list(share = 100*h/(h+m),total = 100*(h+m))
for (key in names(signals)) {
  x <- signals[[key]]
  contrast <- x[,5:8]-x[,1:4]
  stopifnot(max(abs(rowMeans(contrast)-genes[[paste0("adult_",key,"_diff")]])) < 1e-6)
  for (i in 1:4) matched[[paste0(key,"_pair",i)]] <- contrast[,i]
  response[[key]] <- contrast
}
for (key in targets[-(1:2)]) response[[key]] <- as.matrix(genes[paste0("adult_",key,"_diff")])
fields <- c("gene_id","gid","name","chrom","start","end","panel","strand","length","artifact","log_length","density",
           "adult_RNA","adult_q","adult_mc_diff","adult_hmc_diff","adult_ub_diff","adult_atac_diff",
           paste0("adult_",targets,"_diff"),external,extra)
d <- data.frame(genes[fields],log_bp = log2(total[,"length"]),log_junctions = log2(all_junctions$n_junctions+1),
                averages,matched,check.names = FALSE,row.names = NULL)
d$measured_all <- Reduce("&",lapply(raw[rna_sources],function(x) rowMeans(x) >= 10 & complete.cases(x)))
print(table(d$panel,d$measured_all))
write_long(d,file.path(out,"component_genes.tsv.gz"),digits = 12L)
saveRDS(list(raw = raw,response = response,size = size,metadata = lab),file.path(out,"component_inputs.rds"))

# 19m.4  Intersections of signs are descriptive, with no significance filter
# Here exon_down means Salmon in the archived count labels. A separate
# genomic exon measure is available but does not enter this conjunction.
directions <- with(d,data.frame(intron_down = intron_change < 0,exon_down = salmon_change < 0,
   splice_down = junction_change < 0,share_down = adult_share_diff < 0,H_down = adult_hmc_diff < 0,
   M_up = adult_mc_diff > 0,Ac_down = adult_ac_diff < 0,enh_down = adult_enh_diff < 0,gene_down = adult_gene_diff < 0))
write_long(data.frame(d[c("gid","panel","measured_all")],directions),file.path(out,"component_directions.tsv.gz"))
counts <- list()
for (sample in c("all","common")) for (panel in sort(unique(d$panel),method = "radix")) {
  rows <- which(d$panel == panel & (sample == "all" | d$measured_all))
  if (!length(rows)) next
  labels <- directions[rows, ]
  for (key in c("splice_down","H_down","M_up","Ac_down","enh_down","gene_down")) {
    used <- seq_len(match(key,names(labels)))
    joint <- Reduce("&",labels[used])
    counts[[length(counts)+1L]] <- data.frame(sample,panel,n = nrow(labels),through = key,n_joint = sum(joint))
  }
  counts[[length(counts)+1L]] <- data.frame(sample,panel,n = nrow(labels),through = "individual",
     as.list(colSums(labels)),check.names = FALSE)
}
write_long(bind_rows(counts),file.path(out,"component_calls.tsv"))
