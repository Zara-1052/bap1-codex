# 15_cell_identity/section_15i_locus.R
# How exceptional is the Eomes promoter response across stages and assays?
# Unit    Coding-gene promoter or 1 kb tile, with individual library measurements
# Inputs  01 library identities, 02 tracks, 03 promoter/body panels and tiles,
#         15e expressed-gene context and independent GSE339012 signal tracks
# Outputs 15_cell_identity/tables/locus_*, promoter_context.tsv.gz, sorted_promoters.tsv
# From research/R in mariner_env run   Rscript 15_cell_identity/section_15i_locus.R

suppressPackageStartupMessages(library(dplyr))
source("15_cell_identity/locus_contrasts.R")
out <- "15_cell_identity/tables"
external <- "/data2/codex/work/downloads/nuclear"
source_table <- "../investigations/nuclear/results/external_marks.tsv"
chromosome <- "chr9"
locus_start <- 118438000
locus_end <- 118519000
tss <- 118478211
write_tsv <- function(x,name) {
  readr::write_tsv(x,file.path(out,name),num_threads = 1,na = "")
  cat(name,nrow(x),"rows\n")
}
genes <- read_panel("genes","tss")
context <- read.delim(file.path(out,"gene_context.tsv.gz"),na.strings = c("","NA"))
promoter <- filter(genes,name == "Eomes")
body <- filter(read_panel("genes","body"),name == "Eomes")
stopifnot(nrow(promoter) == 1L,nrow(body) == 1L,promoter$tss == tss,promoter$clean)

# 15i.1  Establish the reference population by stable gene identifier
# Use only clean promoters whose coding genes do not overlap another gene.
# Genotype effects did not set the expression threshold. The subsequent
# choice to inspect Eomes and rank multiple marks was exploratory.
eligible <- filter(context,eligible)
matched <- genes %>% filter(clean,!overlapping_gene,ensembl %in% eligible$gene_id_unversioned)
stopifnot(!anyDuplicated(matched$ensembl),"Eomes" %in% matched$name)
reference <- matched %>% select(name,ensembl,chrom,start,end,tss,nref,ncg) %>%
  left_join(select(eligible,gene_id_unversioned,adult_log2FoldChange,p12_log2FoldChange,
                   adult_baseMean,p12_baseMean,frac_UBC,frac_Granule),
            by = c("ensembl" = "gene_id_unversioned"),relationship = "one-to-one") %>%
  mutate(adult_RNA = adult_log2FoldChange,P12_RNA = p12_log2FoldChange)
cat(nrow(reference),"reference promoters\n")
endpoints <- locus_tracks %>% distinct(stage,mark) %>% arrange(stage,mark)
for (i in seq_len(nrow(endpoints))) {
  d <- locus_tracks[locus_tracks$stage == endpoints$stage[i] & locus_tracks$mark == endpoints$mark[i], ]
  prefix <- paste(endpoints$stage[i],endpoints$mark[i],sep = "_")
  signal <- as.matrix(matched[d$track])
  mutant <- d$condition == "mut"
  reference[[paste0(prefix,"_control")]] <- rowMeans(signal[,!mutant])
  reference[[paste0(prefix,"_absolute")]] <- rowMeans(signal[,mutant]) - rowMeans(signal[,!mutant])
  transformed <- log2(signal+.1)
  reference[[prefix]] <- rowMeans(transformed[,mutant]) - rowMeans(transformed[,!mutant])
}

# 15i.2  Rank loss of activation and gain of Polycomb marks in the same direction
# For a tie assign the largest occupied rank. The worst rank displays the
# least extreme result across the chosen endpoints, without a joint p value.
basis <- c("P12_RNA","P12_ac","P12_me3","P12_ub","adult_RNA","adult_ac","adult_me3","adult_ub","adult_atac")
for (name in basis) {
  sign <- if (grepl("_(me3|ub)$",name)) 1 else -1
  reference[[paste0(name,"_rank")]] <- rank(-sign*reference[[name]],ties.method = "max",na.last = "keep")
}
reference$worst_rank <- apply(reference[paste0(basis,"_rank")],1,max)
reference <- arrange(reference,worst_rank)
write_tsv(reference,"promoter_context.tsv.gz")
activation <- c("P12_RNA","adult_RNA","P12_ac","adult_ac","adult_atac")
rules <- list(activation = activation, plus_me3 = c(activation,"P12_me3","adult_me3"),
              plus_me3_ub = c(activation,"P12_me3","adult_me3","P12_ub","adult_ub"))
ranking <- bind_rows(lapply(names(rules),function(rule) {
  worst <- apply(reference[paste0(rules[[rule]],"_rank")],1,max)
  i <- which(reference$name == "Eomes")
  data.frame(rule,worst = worst[i],rank = rank(worst)[i],
             top_five = paste(head(reference$name[order(worst)],5),collapse = ","))
}))
print(ranking)
write_tsv(ranking,"promoter_ranking.tsv")
absolute <- grep("_absolute$",names(reference),value = TRUE)
absolute_ranks <- bind_rows(lapply(absolute,function(name) {
  # The historical ac_ substring matches both H3K27ac and ATAC. Compare
  # the resulting ranks with an explicit test of both active marks.
  direction <- if (grepl("ac_",name,fixed = TRUE)) 1 else -1
  revised <- if (grepl("_(ac|atac)_",name)) 1 else -1
  x <- reference[[name]]
  data.frame(mark = name,historical_rank = rank(x*direction)[reference$name == "Eomes"],
             loss_at_activation_marks_rank = rank(x*revised)[reference$name == "Eomes"])
}))
write_tsv(absolute_ranks,"promoter_absolute_ranking.tsv")

# 15i.3  Resolve promoter, body and local tiles by assay and sample
# Primary expression and peak counts describe different measurement units.
# For chromatin, use log2(raw) only on positive promoter/body measurements.
# For the local map use log2(raw + 0.1), including zero-signal tiles.
tiles <- filter(read_tiles(chromosome),start >= locus_start,start < locus_end)
regions <- bind_rows(mutate(promoter,region = "promoter"),mutate(body,region = "body"),
                     mutate(tiles,region = "tile"))
stopifnot(nrow(tiles) == 81L)
results <- chromatin <- dna <- dna_tests <- list()
for (i in seq_len(nrow(regions))) {
  row <- regions[i, ]
  key <- row[c("region","start","end","nref","ncg")]
  intensity <- as.numeric(row[locus_tracks$track])
  scales <- if (row$region != "tile" && min(intensity) > 0) c("log2","log2_plus_0.1") else "log2_plus_0.1"
  for (scale in scales) {
    value <- log2(intensity + if (scale == "log2") 0 else .1)
    results[[length(results)+1L]] <- data.frame(key,scale,chromatin_effect(value),row.names = NULL)
    chromatin[[length(chromatin)+1L]] <- data.frame(
       locus_tracks[c("track","stage","condition","batch","mark")],key,scale,
       signal = intensity,value,row.names = NULL)
  }
  if (row$ncg > 0) {
    # Each CpG contributes equally. Calculate mCG, hmCG and their sum in
    # percentage points, respecting the sex-by-batch exchange strata.
    cg <- dna_effect(dna_matrix(row))
    results[[length(results)+1L]] <- data.frame(key,scale = "percentage_points",cg$effects,row.names = NULL)
    dna[[length(dna)+1L]] <- data.frame(cg$libraries,key,scale = "percentage_points",row.names = NULL)
    if (row$region != "tile") dna_tests[[row$region]] <- data.frame(region = row$region,cg$effects)
  }
}
effects <- bind_rows(results)
print(select(filter(effects,region == "promoter"),stage,mark,scale,wt,mut,delta,lo,hi,p_perm))
write_tsv(effects,"locus_effects.tsv")
write_tsv(bind_rows(chromatin),"locus_libraries.tsv.gz")
write_tsv(bind_rows(dna),"locus_dna.tsv.gz")
write_tsv(age_interaction(bind_rows(dna_tests)),"dna_interactions.tsv")
peaks <- bind_rows(lapply(unique(locus_tracks$mark),function(mark) {
  d <- read.delim(file.path("03_regions/tables",paste0(mark,".tsv.gz")))
  d <- filter(d,chrom == chromosome,end > locus_start,start < locus_end)
  d$mark <- mark
  d
}))
write_tsv(peaks,"locus_diffbind.tsv")

# 15i.4  Is the promoter measured independently in granule-enriched material?
# Each public track is unreplicated. Use all clean coding chr9 promoters as
# the common percentile reference, including those silent in bulk RNA.
# Stable IDs recover Tafa2 despite its historical Fam19a2 label.
target <- c("Eomes","Gabra6","Zic1","Dnmt1","Bap1","Hcrtr2",
            filter(context,det_UBC >= 350,frac_UBC >= .45)$gene)
ids <- context$gene_id_unversioned[match(target,context$gene)]
selected <- filter(genes,ensembl %in% ids)
background <- filter(genes,clean,chrom == chromosome)
stopifnot(nrow(selected) == length(target),!anyDuplicated(selected$name))
cat("Historical names absent from M25",toString(setdiff(target,selected$name)),
    "recovered as",toString(setdiff(selected$name,target)),"\n")
# Clip each original BigWig run to the interval. Weight by covered bases
# rather than assuming uncovered positions have measured zero signal.
mean_on_span <- function(track,chr,start,end) {
  runs <- reticulate::py_to_r(track$intervals(chr,as.integer(start),as.integer(end)))
  if (is.null(runs)) return(NA_real_)
  a <- do.call(rbind,lapply(runs,unlist))
  bp <- pmin(a[,2],end) - pmax(a[,1],start)
  sum(bp * a[,3]) / sum(bp)
}
bw <- reticulate::import("pyBigWig",convert = FALSE)
manifest <- read.delim(source_table,quote = "")
sorted <- list()
for (file in manifest$file) {
  path <- file.path(external,file)
  stopifnot(strsplit(system2("sha256sum",shQuote(path),stdout = TRUE)," +")[[1]][1] ==
              manifest$sha256[match(file,manifest$file)])
  track <- bw$open(path)
  stopifnot(reticulate::py_to_r(track$chroms(chromosome)) == 124595110L)
  measure <- function(regions) mapply(function(chr,start,end) mean_on_span(track,chr,start,end),
                                     regions$chrom,regions$start,regions$end,USE.NAMES = FALSE)
  bg <- measure(background)
  value <- measure(selected)
  track$close()
  stopifnot(all(is.finite(bg)))
  sorted[[file]] <- data.frame(file,gene = selected$name,selected[c("chrom","start","end")],
      n_chr9 = length(bg),value,chr9_median = median(bg),
      chr9_percentile = 100*vapply(value,function(x) mean(bg <= x),numeric(1)))
  cat(file,"Eomes",value[selected$name == "Eomes"],"\n")
}
write_tsv(bind_rows(sorted),"sorted_promoters.tsv")
