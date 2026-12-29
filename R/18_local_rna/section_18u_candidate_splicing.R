# 18_local_rna/section_18u_candidate_splicing.R
# Do the selected changes show local annotated splicing or a new splice with independent alignment support?
# Unit    One candidate, library and exact interbase junction, with 250 bp RNA profiles
# Inputs  18s,t candidates and splice models, 18e library factors, indexed mm10 FASTA, STAR BAMs and SJ tables
# Outputs 18_local_rna/tables/tile_case_{profiles,junctions}.tsv.gz and tile_case_junctions_pooled.tsv
# From research/R in cleave run   Rscript 18_local_rna/section_18u_candidate_splicing.R

suppressPackageStartupMessages({library(Rsamtools);library(cigarillo);library(dplyr)})
source("17_introns/paired_alignments.R")
source("12_splicing/read_blocks.R")
source("18_local_rna/tile_measurements.R")
source("18_local_rna/indexed_reads.R")
out <- "18_local_rna/tables"
bam_dir <- "/data2/rs_256/rnaseq/mouse/aligned"
fasta <- FaFile("/data2/codex/work/reference_data/mm10.fa")
sizes <- read.delim("/data2/codex/work/reference_data/mm10.fa.fai",header = FALSE)
cases <- read.delim(file.path(out,"tile_cases.tsv.gz"))
meta <- read.delim(file.path(out,"sample_normalization.tsv"))

# 18u.1  Reopen the original alignments at the selected positions
# Take the same 10 kb strand-specific profiles as at the RING1B summits.
# The query names carry the site number, so fragments at adjacent tiles
# remain distinct observations even when fetched from one BAM region.
profiles <- junctions <- list()
for (i in seq_len(nrow(meta))) {
  sample <- meta$public_name[i]
  bam <- file.path(bam_dir,paste0(sample,"_Aligned.sortedByCoord.out.bam"))
  regions <- summit_reads(bam,cases,max(sizes[[2]]),sample)
  loc <- expand.grid(site_id = cases$site_id,strand = c("+","-"),start = profile_bins[,1],stringsAsFactors = FALSE)
  profiles[[sample]] <- data.frame(loc,end = loc$start+250L,sample,condition = meta$condition[i],
      base_count = as.vector(regions$b),scaled_depth = as.vector(regions$b)/250/meta$size_factor[i])
  near <- regions$junctions %>% filter(pmin(abs(left-center),abs(right-center)) <= 500) %>%
     mutate(condition = meta$condition[i],normalized = fragments/meta$size_factor[i]) %>% dplyr::select(-center)
  # The STAR SJ table uses inclusive 1-based intron ends. The reader
  # subtracts one from the start to compare interbase coordinates.
  sj <- star_junctions(file.path(bam_dir,paste0(sample,"_SJ.out.tab")),unique(near$chrom)) %>%
    transmute(chrom,left = intron_start,right = intron_end,STAR_strand = strand,STAR_motif = motif,
              STAR_annotated = annotated,STAR_unique = unique_reads,STAR_max_overhang = overhang)
  junctions[[sample]] <- near %>% left_join(sj,by = c("chrom","left","right"),relationship = "many-to-one") %>%
    mutate(across(c(STAR_strand,STAR_motif,STAR_annotated),~coalesce(.x,-1L)),
           across(c(STAR_unique,STAR_max_overhang),~coalesce(.x,0L)))
  cat(sample,nrow(near),"nearby splice records,",sum(is.na(match(paste(near$chrom,near$left,near$right),
                                                            paste(sj$chrom,sj$left,sj$right)))),"without STAR support\n")
}
profiles <- bind_rows(profiles)
junctions <- bind_rows(junctions)
for (version in c("M10","M25")) {
  known <- read.delim(file.path(out,paste0("tile_case_known_",version,".tsv.gz")))
  known[[version]] <- TRUE
  junctions <- left_join(junctions,known,by = c("chrom","strand","left","right"),relationship = "many-to-one")
  junctions[[version]][is.na(junctions[[version]])] <- FALSE
}

# 18u.2  Inspect splice motifs independently from the STAR call
# Retrieve the two intronic bases at each end. On the minus strand reverse
# complement the four bases together to recover donor then acceptor.
donor <- GRanges(junctions$chrom,IRanges(junctions$left+1L,width = 2L))
acceptor <- GRanges(junctions$chrom,IRanges(junctions$right-1L,width = 2L))
bases <- Biostrings::xscat(scanFa(fasta,param = donor),scanFa(fasta,param = acceptor))
reverse <- junctions$strand == "-"
bases[reverse] <- Biostrings::reverseComplement(bases[reverse])
bases <- toupper(as.character(bases))
junctions$motif <- paste0(substr(bases,1,2),"-",substr(bases,3,4))

# 18u.3  Require recurrent, distinct support before calling a mutant-only splice
# Missing STAR records have unique count zero. Preserve their explicit
# strand/annotation sentinel of −1 in the library-level table.
pooled <- junctions %>% group_by(site_id,chrom,strand,left,right,motif,M10,M25,condition) %>%
  summarise(raw = sum(fragments),distinct = sum(distinct),normalized = sum(normalized),
            nlib = n_distinct(sample),STAR_unique = sum(STAR_unique),.groups = "drop") %>%
  tidyr::pivot_wider(names_from = condition,values_from = c(raw,distinct,normalized,nlib,STAR_unique),values_fill = 0) %>%
  mutate(repeat_mut_only = raw_ctrl == 0 & raw_mut >= 3 & nlib_mut >= 2 & distinct_mut >= 3)
print(pooled %>% filter(repeat_mut_only | site_id == "w30673") %>%
        dplyr::select(site_id,motif,M10,M25,raw_ctrl,raw_mut,nlib_mut,STAR_unique_mut,repeat_mut_only))
readr::write_tsv(profiles,file.path(out,"tile_case_profiles.tsv.gz"),num_threads = 1)
readr::write_tsv(junctions,file.path(out,"tile_case_junctions.tsv.gz"),num_threads = 1)
readr::write_tsv(pooled,file.path(out,"tile_case_junctions_pooled.tsv"),num_threads = 1)
cat("Saved",nrow(pooled),"distinct candidate junctions and",nrow(profiles),"profile values to",out,"\n")
