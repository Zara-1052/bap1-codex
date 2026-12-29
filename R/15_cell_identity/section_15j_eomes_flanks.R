# 15_cell_identity/section_15j_eomes_flanks.R
# Do Eomes flanks and gene interior shift together in their CG modifications?
# Unit    Common CpG in a specified window, then individual library or pool
# Inputs  01 sites and WGBS, 02 tracks, 03 gene and RING1B panels and tiles
# Outputs 15_cell_identity/tables/cg_*, ring_neighbors.tsv, ring_libraries.tsv
# From research/R in mariner_env run   Rscript 15_cell_identity/section_15j_eomes_flanks.R

suppressPackageStartupMessages(library(dplyr))
source("15_cell_identity/locus_contrasts.R")
out <- "15_cell_identity/tables"
chromosome <- "chr9"
left <- 118450000
right <- 118502000
tss <- 118478211
regions <- data.frame(
  region = c("upstream","promoter","body","interior","downstream","downstream_nonoverlap"),
  start = c(118468000,tss-1000,tss,118480000,118486000,118486132),
  end = c(118470000,tss+1000,118486132,118486000,118488000,118488000))
write_tsv <- function(x,file) {
  readr::write_tsv(x,file.path(out,file),na = "",num_threads = 1)
  cat(file,nrow(x),"rows\n")
}

# 15j.1  Select reference CpGs observed in all 16 libraries
# Reproduce the original storage boundary. The site fractions and per-site
# percentages were computed in single precision. Aggregate the selected rows
# into the interval estimates after their conversion to double precision.
sites <- read_sites(chromosome)
wgbs <- readRDS(file.path("01_measurements/wgbs",paste0(chromosome,".rds")))
stopifnot(identical(sites$pos,wgbs$pos),identical(dimnames(sites$milli)[[2]],chemistry$sample_id))
keep <- sites$common & sites$pos >= left & sites$pos < right
pos <- sites$pos[keep]
values <- float32(100 * float32(sites$milli[keep, , ] / 1000))
pilot <- wgbs$counts[keep, , ]
pilot_ids <- dimnames(pilot)[[2]]
stopifnot(identical(pilot_ids,c("ctrl_3139","ctrl_3200","mut_3201","mut_3391")))
depth <- pilot[, ,1] + pilot[, ,2]
detail <- data.frame(pos)
for (i in seq_len(nrow(chemistry))) for (mark in c("mc","hmc")) {
  detail[[paste(chemistry$sample_id[i],mark,sep = "_")]] <- values[,i,mark]
}
for (id in pilot_ids) for (quantity in c("m","u")) {
  detail[[paste(id,quantity,sep = "_")]] <- pilot[,id,quantity]
}
for (mark in c("mc","hmc","sum")) {
  mat <- if (mark == "sum") float32(values[, ,1] + values[, ,2]) else values[, ,mark]
  for (age in c("P12","adult")) for (condition in c("control","mutant")) {
    subset <- mat[,chemistry$stage == age & chemistry$condition == condition,drop = FALSE]
    stopifnot(ncol(subset) == 4L)
    total <- Reduce(function(x,y) float32(x+y), as.data.frame(subset))
    detail[[paste(age,condition,mark,sep = "_")]] <- float32(total / 4)
  }
}
write_tsv(detail,"cg_local.tsv.gz")

# 15j.2  Retain exact interval identities and all four pilot pairs
# WGBS pilots measure total modification. For each pair restrict both assays
# to dyads covered in the two WGBS libraries. The evoC point uses all eight
# adult libraries on that subset, rather than only the pilot animals.
profiles <- tests <- libraries <- pairs <- list()
for (i in seq_len(nrow(regions))) {
  r <- regions[i, ]
  within <- pos >= r$start & pos < r$end
  r$nref <- sum(sites$pos >= r$start & sites$pos < r$end)
  r$ncg <- sum(within)
  profiles[[r$region]] <- apply(values[within, , ,drop = FALSE],c(2,3),mean)
  result <- dna_effect(profiles[[r$region]])
  tests[[r$region]] <- data.frame(r,result$effects,row.names = NULL)
  libraries[[r$region]] <- data.frame(r,result$libraries,row.names = NULL)
  for (ctrl in 1:2) for (mutant in 3:4) {
    use <- within & depth[,ctrl] > 0 & depth[,mutant] > 0
    point <- data.frame(r,ctrl = pilot_ids[ctrl],mut = pilot_ids[mutant],shared = sum(use),
                        delta_bs = NA_real_,delta_evoC = NA_real_)
    if (any(use)) {
      control <- 100 * pilot[use,ctrl,"m"] / depth[use,ctrl]
      mutant_values <- 100 * pilot[use,mutant,"m"] / depth[use,mutant]
      point$delta_bs <- mean(mutant_values) - mean(control)
      delta <- float32(detail$adult_mutant_sum[use] - detail$adult_control_sum[use])
      point$delta_evoC <- float32(mean(delta))
    }
    pairs[[length(pairs)+1L]] <- point
  }
}
for (region in c("upstream","downstream_nonoverlap")) {
  label <- paste0(region,"_minus_interior")
  result <- dna_effect(profiles[[region]] - profiles$interior)
  tests[[label]] <- data.frame(region = label,result$effects)
  libraries[[label]] <- data.frame(region = label,result$libraries)
}
effects <- bind_rows(tests)
print(filter(effects,region %in% c("interior","upstream","downstream_nonoverlap")) %>%
        select(region,ncg,stage,mark,delta,lo,hi,p_perm))
write_tsv(effects,"cg_local_effects.tsv")
write_tsv(bind_rows(libraries),"cg_local_samples.tsv")
write_tsv(bind_rows(pairs),"cg_wgbs.tsv")
write_tsv(age_interaction(effects),"cg_interactions.tsv")

# 15j.3  Compare the five selected RING1B gains to all other gains
# Rank the adult change in total modification from lowest to highest. Site
# density and average modification can affect the observed contrast. Show
# peer groups using either age, preserving selection on pooled outcome.
ring_rows <- list()
for (window in c("core","near","body")) {
  x <- read_panel("ring",window) %>% filter(clean,direction == "gain",ncg > 0)
  peaks <- select(x,chrom,start,end,center,Fold,FDR,ncg,nref,any_island)
  mc <- as.matrix(x[paste0(chemistry$sample_id,"_mc")])
  hmc <- as.matrix(x[paste0(chemistry$sample_id,"_hmc")])
  total <- 100 * (mc + hmc)
  for (age in c("P12","adult")) {
    at_age <- chemistry$stage == age
    control <- rowMeans(total[,at_age & chemistry$condition == "control"])
    mutant <- rowMeans(total[,at_age & chemistry$condition == "mutant"])
    peaks[[paste0(age,"_ctrl")]] <- control
    peaks[[paste0(age,"_mut")]] <- mutant
    peaks[[paste0(age,"_delta")]] <- mutant-control
    peaks[[paste0(age,"_avg")]] <- rowMeans(total[,at_age])
  }
  peaks$rank <- rank(peaks$adult_delta,ties.method = "max")
  local <- peaks$chrom == chromosome & peaks$center >= left & peaks$center <= right
  cat(window,nrow(peaks),"eligible,",sum(local),"local. Mean change",mean(peaks$adult_delta),"points\n")
  for (i in which(local)) {
    focal <- peaks[i, ]
    for (definition in c("all","same_age_mean","early_mean")) {
      other <- peaks[!local, ]
      if (definition != "all") {
        col <- if (definition == "same_age_mean") "adult_avg" else "P12_avg"
        same_density <- other$ncg >= .5*focal$ncg & other$ncg <= 2*focal$ncg
        same_mean <- abs(other[[col]] - focal[[col]]) <= 5
        other <- other[same_density & same_mean, ]
      }
      ring_rows[[length(ring_rows)+1L]] <- data.frame(focal,window,n_total = nrow(peaks),
        comparison = definition,peers = nrow(other),median = median(other$adult_delta),
        mean = mean(other$adult_delta),at_least_as_low = sum(other$adult_delta <= focal$adult_delta))
    }
  }
}
write_tsv(bind_rows(ring_rows),"ring_neighbors.tsv")

# 15j.4  RING1B signal in the promoter and local 1 kb bins
# Compare each of the six primary adult tracks rather than a single chosen pair.
tracks <- read.delim("02_chromatin_signals/tables/individual_tracks.tsv")
tracks <- filter(tracks,role == "primary",mark == "ring")
promoter <- filter(read_panel("genes","tss"),name == "Eomes")
tiles <- filter(read_tiles(chromosome),start >= left,start < right)
windows <- bind_rows(mutate(promoter,region = "promoter"),mutate(tiles,region = "tile"))
ring_libraries <- bind_rows(lapply(seq_len(nrow(windows)),function(i) {
  data.frame(tracks[c("stage","mark","track","batch","condition")],
             windows[i,c("region","start","end")],signal = as.numeric(windows[i,tracks$track]),row.names = NULL)
}))
print(contrast_libraries(log2(ring_libraries$signal[ring_libraries$region == "promoter"]),
                         tracks$condition == "mut",tracks$batch))
write_tsv(ring_libraries,"ring_libraries.tsv")
