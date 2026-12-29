# 18_local_rna/section_18s_tile_cases.R
# Which broad-panel candidates merit closer inspection of their transcript context?
# Unit    A selected tile, its host model and strand-specific counts per library
# Inputs  18a,l panel and screens, 17b tile profiles, 18e normalization, 10d gene models
# Outputs 18_local_rna/tables/tile_cases.tsv.gz, tile_case_libraries.tsv and tile_case_selection.rds
# From research/R in cleave run   Rscript 18_local_rna/section_18s_tile_cases.R

suppressPackageStartupMessages(library(dplyr))
out <- "18_local_rna/tables"
x <- as.data.frame(readRDS(file.path(out,"windows.rds")))
d <- readRDS(file.path(out,"tile_per_window.rds"))
meta <- read.delim(file.path(out,"sample_normalization.tsv"))
genes <- read.delim("10_rna/tables/salmon_adult_adjusted_genes.tsv")
stopifnot(identical(x$chrom,d$chrom),all(x$start == d$start),all(x$end == d$end))

# 18s.1  Include focal, antisense and two-direction screen hits
# The first two groups include every dual-mark screen hit in the primary
# normal gain or loss direction. The final group deliberately seeks an
# intergenic focal increase with H3K4me3 gain alone.
screen <- d$train_test_focal | d$train_test_anti | d$both_directions
decisions <- data.frame(id = seq_len(nrow(x))-1L,gain_both_screen = x$gain11 & x$flag_both & screen,
  loss_both_screen = x$loss11 & x$flag_both & screen,
  gain_k4only_intergenic_screen = x$gain11 & x$flag_k4_alone & x$distal & !x$ring_tested &
                                 x$all_body > 2000 & d$train_test_focal)
selections <- rowSums(decisions[-1])
stopifnot(all(selections <= 1L))
i <- which(selections == 1L)
selected <- decisions[i, ]
saveRDS(decisions,file.path(out,"tile_case_selection.rds"))
cases <- data.frame(x[i, ],d[i,setdiff(names(d),names(x))],site_id = paste0("w",selected$id),
   selection = case_when(selected$gain_both_screen ~ "gain_both_screen",
                         selected$loss_both_screen ~ "loss_both_screen",
                         selected$gain_k4only_intergenic_screen ~ "gain_k4only_intergenic_screen",
                         TRUE ~ ""),row.names = NULL)
print(table(cases$selection))

# 18s.2  Match stable host IDs and retain missing M10 measurements
host <- genes %>% select(gene_id_unversioned,gene_symbol,baseMean,log2FoldChange,ci95_low_log2,ci95_high_log2,padj) %>%
  rename_with(~paste0("hostmodel_",.x))
cases$hostmodel_gene_id_unversioned <- sub("\\..*$","",cases$host_id)
unmatched <- anti_join(cases,host,by = "hostmodel_gene_id_unversioned")
print(unmatched[c("site_id","chrom","start","host_id","host_name")])
cases <- left_join(cases,host,by = "hostmodel_gene_id_unversioned",relationship = "many-to-one")
print(cases[c("site_id","host_name","host_strand","ctrl_frag_raw","mut_frag_raw","hostmodel_log2FoldChange")])
readr::write_tsv(cases,file.path(out,"tile_cases.tsv.gz"),num_threads = 1)

# 18s.3  Restore the individual-strand library totals from the original grid
# The 500 bp core uses bins 8 and 9. The central 1 kb uses bins 7 through
# 10. The twelve remaining bins span 3 kb of flanks.
results <- list()
for (lib in seq_len(nrow(meta))) {
  sample <- meta$public_name[lib]
  z <- readRDS(file.path("18_local_rna/tiles",paste0(sample,".rds")))
  for (s in 1:2) {
    bases <- z$b[i,s, ]
    results[[length(results)+1L]] <- data.frame(site_id = cases$site_id,sample,pair = meta$pair[lib],
      condition = meta$condition[lib],strand = c("+","-")[s],fragments = z$n[i,s],
      normalized = z$n[i,s]/meta$size_factor[lib],junction_endpoints = z$j[i,s],
      core500_bases = rowSums(bases[,8:9]),core1000_bases = rowSums(bases[,7:10]),
      flank_bases = rowSums(bases[,c(1:6,11:16)]))
  }
}
observations <- bind_rows(results)
readr::write_tsv(observations,file.path(out,"tile_case_libraries.tsv"),num_threads = 1)
cat("Saved",nrow(cases),"cases and",nrow(observations),"library-strand measurements to",out,"\n")
