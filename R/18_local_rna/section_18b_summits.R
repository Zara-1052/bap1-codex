# 18_local_rna/section_18b_summits.R
# Which sites exhibit incomplete DNA acquisition, and where should RNA be readily visible?
# Unit    One RING1B summit or one expressed M10 coding gene start
# Inputs  45 early-only summit panel and 10a,d adult control abundance and annotation
# Outputs 18_local_rna/tables/sites.tsv, membership.rds and tss_sampling.tsv.gz
# From research/R in mariner_env run   Rscript 18_local_rna/section_18b_summits.R

suppressPackageStartupMessages(library(dplyr))
source("shared/formats.R")
out <- "18_local_rna/tables"
rna <- "10_rna/tables"
panel_path <- Sys.getenv("RNA_SUMMITS", "45_acquisition/tables/ring_early_only.rds")
sampling_seed <- 2218L
thresholds <- c(10,40,150,600,3000)
per_group <- 40L
chromosomes <- read.delim("/data2/codex/work/reference_data/mm10.fa.fai", header = FALSE)
sizes <- setNames(chromosomes[[2]],chromosomes[[1]])

# 18b.1  Count once, then return each summit to all its discovery groups
# One site may enter more than one early/late assignment. The position and
# chromatin class must agree before using the same RNA measurement for each.
membership <- if (endsWith(panel_path,".rds")) as.data.frame(readRDS(panel_path)) else read_parquet(panel_path)
summits <- membership %>%
  distinct(row,chrom,center,group,distal,nearest_name) %>%
  mutate(site_id = paste0("r",row),known_strand = ".")
repeated <- summits %>% add_count(row) %>% filter(n > 1L)
if (nrow(repeated)) {print(head(repeated));stop("Different assignments disagree on summit identity")}
stopifnot(!anyDuplicated(membership[c("row","early","late")]))
print(count(membership,early,late,group,distal))
saveRDS(membership,file.path(out,"membership.rds"))

# 18b.2  Select starts by control expression before looking at local alignments
# Use a gene's annotated start in transcript orientation. For a minus-strand
# gene the last included base is end−1. A complete 10 kb window must fit.
genes <- read.delim(file.path(rna,"gencode_vM10_genes_bed_coordinates.tsv"))
expression <- read.delim(file.path(rna,"salmon_adult_adjusted_normalized_counts.tsv"))
meta <- read.delim(file.path(rna,"public_rnaseq_biology.tsv"))
control <- meta$accession[meta$stage == "adult" & meta$condition == "ctrl"]
stopifnot(length(control) == 7L)
expression$control_mean <- rowMeans(expression[control])
unquantified <- anti_join(genes,expression,by = "gene_id")
starts <- genes %>%
  inner_join(expression[c("gene_id","control_mean")],by = "gene_id",relationship = "one-to-one") %>%
  filter(chrom %in% paste0("chr",1:19),biotype == "protein_coding",end - start >= 1000) %>%
  mutate(center = ifelse(strand == "+",start,end-1L),
         abundance = cut(control_mean,thresholds,right = FALSE,
            labels = sprintf("[%s, %s)",head(thresholds,-1),tail(thresholds,-1)))) %>%
  filter(center >= 5000,center + 5000 <= sizes[chrom])
cat(nrow(unquantified),"gene IDs absent from normalized counts\n")
print(table(starts$abundance,useNA = "always"))

# 18b.3  Draw 40 genes without replacement in each stratum
# NumPy's legacy RandomState supplies the permutations used in the source.
# Draw successive groups from the same stream and save every sampled ID.
np <- reticulate::import("numpy",convert = FALSE)
stream <- np$random$RandomState(sampling_seed)
groups <- split(seq_len(nrow(starts)),starts$abundance)
chosen <- lapply(groups,function(rows) {
  number <- array_from_file(stream$choice(length(rows),size = per_group,replace = FALSE))
  rows[number+1L]
})
starts$draw <- match(seq_len(nrow(starts)),unlist(chosen))
known <- starts %>% filter(!is.na(draw)) %>%
  transmute(row = -1L,site_id = paste0("t_",gene_id),chrom,center,group = "TSS_control",
            distal = FALSE,nearest_name = gene_symbol,known_strand = strand,control_mean,abundance = as.character(abundance))
sites <- bind_rows(summits,known) %>% arrange(chrom,center,site_id)
stopifnot(!anyDuplicated(sites$site_id),all(sites$center >= 5000),
          all(sites$center + 5000 <= sizes[sites$chrom]))
print(filter(sites,site_id %in% c("r30","r361","r744")))
readr::write_tsv(starts,file.path(out,"tss_sampling.tsv.gz"),num_threads = 1)
readr::write_tsv(sites,file.path(out,"sites.tsv"),num_threads = 1)
cat("Saved",nrow(summits),"distinct RING1B summits and",nrow(known),"promoter controls to",out,"\n")
