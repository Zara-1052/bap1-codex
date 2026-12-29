# 18_local_rna/section_18y3_held_out_dna.R
# Does the adult DNA comparison use the pools that selected the windows?
# Unit    A common CpG, averaged within each tile and pool before contrasting groups
# Inputs  01b,c positions and integer counts, 45a pool offsets, 18a windows, 18y distance decisions
# Outputs 18_local_rna/audit/tile_T_L2.tsv.gz, local_rna_L2_dna*, screen_audit.tsv.gz and local_rna_batch_split*
# From research/R in mariner_env run   Rscript 18_local_rna/section_18y3_held_out_dna.R

suppressPackageStartupMessages(library(dplyr))
source("shared/measurements.R")
out <- "18_local_rna/audit"
pools <- read.delim("45_acquisition/tables/libraries.tsv") %>% arrange(offset)
tiles <- readRDS("18_local_rna/tables/windows.rds")
tiles$row <- seq_len(nrow(tiles))-1L
distance <- read.delim(file.path(out,"gene_distance_decisions.tsv"))
np <- reticulate::import("numpy",convert = FALSE)
print(pools)
stopifnot(identical(pools$offset,0:15),all(pools$stage[1:8] == "P12"),all(pools$stage[9:16] == "adult"),
          all(pools$batch[9:16] == rep(1:2,4L)))

# 18y3.1  Derive DNA percentages directly from integer counts
# The two original audits used either direct sums per tile or differences
# of cumulative double-precision sums over a whole chromosome. Implement
# both on the same classified observations. Only the second uses NumPy
# cumulative addition to preserve the order and precision of subtraction.
tile_dna <- function(chrom) {
  d <- tiles[tiles$chrom == chrom, ]
  sites <- read_sites(chrom)
  young <- read_counts("P12",chrom)
  adult <- read_counts("adult",chrom)
  counts <- function(field) cbind(young[,,field],adult[,,field])[,pools$sample_id]
  modified <- counts("num_modC")
  depth <- modified+counts("num_C")
  stopifnot(nrow(modified) == length(sites$pos),all(modified <= depth))
  common <- rowSums(depth > 0) == 16L
  position <- sites$pos[common]
  left <- findInterval(d$start-1L,position)
  right <- findInterval(d$end-1L,position)
  n <- right-left
  if (any(n <= 0)) {print(d[which(n <= 0)[1],1:6]);stop("Empty tile")}
  # Start and end refer to the plus-strand C. Selected tiles are disjoint.
  rows <- rep(seq_len(nrow(d)),n)
  index <- rep(left,n)+sequence(n)
  stopifnot(all(position[index] >= d$start[rows]),all(position[index] < d$end[rows]))
  direct <- prefix <- matrix(0,nrow(d),16L,dimnames = list(NULL,paste0("T",0:15)))
  for (j in 1:16) {
    percent <- 100*modified[common,j]/depth[common,j]
    direct[,j] <- rowsum(percent[index],rows,reorder = FALSE)[,1]/n
    cumulative <- c(0,array_from_file(np$cumsum(percent)))
    prefix[,j] <- (cumulative[right+1L]-cumulative[left+1L])/n
  }
  cat(chrom,nrow(d),"tiles,",sum(n),"CpGs, maximum difference in means",max(abs(prefix-direct)),"pp\n")
  list(direct = data.frame(row = d$row,direct,n_mine = n),prefix = data.frame(row = d$row,prefix,n_mine = n))
}
by_chr <- lapply(paste0("chr",1:19),tile_dna)
direct <- bind_rows(lapply(by_chr,"[[","direct")) %>% arrange(row)
prefix <- bind_rows(lapply(by_chr,"[[","prefix")) %>% arrange(row)
stopifnot(identical(tiles$row,prefix$row),identical(tiles$row,direct$row))
readr::write_tsv(prefix,file.path(out,"tile_T_L2.tsv.gz"),num_threads = 1)
saveRDS(direct,file.path(out,"tile_T_direct.rds"))

# 18y3.2  Compare batch 2, batch 1 and all adult pools
# Use the public library offsets shown above. In the first assignment,
# adult controls in batch 1 and P12 suffix 1 define the discovery screen.
# The adult response instead uses batch 2, matched by sex.
direct_cases <- distance %>% filter(auditor) %>% left_join(direct,by = "row",relationship = "one-to-one") %>%
  transmute(row,chrom,n_dyads = n_mine,study_total_adult11 = total_adult11,zero_core,zero_4kb,
    heldout_b2 = ((T13-T9)+(T15-T11))/2,selection_b1 = ((T12-T8)+(T14-T10))/2,
    all_adult = (heldout_b2+selection_b1)/2,screen_change = (T8+T10)/2-(T0+T2)/2,
    P12_effect = ((T4-T0)+(T6-T2)+(T5-T1)+(T7-T3))/4)
effects <- c("heldout_b2","selection_b1","all_adult","P12_effect")
by_detection <- direct_cases %>% group_by(zero_4kb) %>% summarise(across(all_of(effects),mean),.groups = "drop") %>%
   mutate(zero_4kb = ifelse(zero_4kb,"True","False"))
overall <- direct_cases %>% summarise(zero_4kb = "all_541",across(all_of(effects),mean))
summaries <- bind_rows(by_detection,overall)
print(summaries)
cat("Maximum discrepancy with the stored 541 tile outcome",
    max(abs(direct_cases$heldout_b2-direct_cases$study_total_adult11)),"pp\n")
readr::write_tsv(direct_cases,file.path(out,"local_rna_L2_dna.tsv"),num_threads = 1)
readr::write_tsv(summaries,file.path(out,"local_rna_L2_dna_summary.tsv"),num_threads = 1)

# 18y3.3  Test selection in every panel window, including the opposite tail
# Compare the alternative screen with gain11 to expose the pool identities.
screen <- prefix %>% mutate(b2 = ((T13-T9)+(T15-T11))/2,b1 = ((T12-T8)+(T14-T10))/2,
       all_adult = (b1+b2)/2,screen11 = (T8+T10)/2-(T0+T2)/2,screen22 = (T9+T11)/2-(T1+T3)/2,
       total_adult11 = tiles$total_adult11,gain11 = tiles$gain11,
       n_study = tiles$n,study_screen11 = tiles$screen11)
check <- screen %>% summarise(n_tiles = n(),count_changes = sum(n_mine != n_study),
     max_b2_gap = max(abs(b2-total_adult11)),max_b1_gap = max(abs(b1-total_adult11)),
     max_screen_gap = max(abs(screen11-study_screen11)),
     screen11_equal = mean((screen11 >= 20) == gain11),screen22_equal = mean((screen22 >= 20) == gain11))
print(check)
readr::write_tsv(screen %>% select(-matches("^T[0-9]+$")),file.path(out,"screen_audit.tsv.gz"),num_threads = 1)
readr::write_tsv(check,file.path(out,"screen_agreement.tsv"),num_threads = 1)

# 18y3.4  Preserve the first edge-defined batch summary, then use the intended center
# Show exactly which sites differ in 18y. The edge comparison remains a
# sensitivity. Only the center comparison addresses the 541-site claim.
get_batch <- function(d) {
  d %>% summarise(n = n(),held_out_b2 = mean(b2),selecting_b1 = mean(b1),all_pairs = mean(all_adult),
                 study_total_adult11 = mean(total_adult11),min_screen11 = min(screen11))
}
matched <- distance %>% select(row,edge,centered,zero_4kb) %>% left_join(screen,by = "row",relationship = "one-to-one")
first <- filter(matched,edge)
centers <- filter(matched,centered)
original <- get_batch(first)
variants <- bind_rows(edge = original,edge_zero = get_batch(filter(first,zero_4kb)),
                      center = get_batch(centers),center_zero = get_batch(filter(centers,zero_4kb)),.id = "population")
corrected <- bind_rows(all_541 = centers,zero_4kb_170 = filter(centers,zero_4kb),.id = "set") %>%
  group_by(set) %>% summarise(n = n(),held_out_batch2 = mean(b2),selecting_batch1 = mean(b1),
     all_four_pairs = mean(all_adult),per_pool_b1_F = mean(T12-T8),per_pool_b1_M = mean(T14-T10),
     per_pool_b2_F = mean(T13-T9),per_pool_b2_M = mean(T15-T11),.groups = "drop")
print(variants)
readr::write_tsv(original,file.path(out,"local_rna_batch_split.tsv"),num_threads = 1)
readr::write_tsv(variants,file.path(out,"batch_by_boundary.tsv"),num_threads = 1)
readr::write_tsv(corrected,file.path(out,"local_rna_batch_split_541.tsv"),num_threads = 1)
cat("Saved both measurement methods and both boundary conventions to",out,"\n")
