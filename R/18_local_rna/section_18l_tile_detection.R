# 18_local_rna/section_18l_tile_detection.R
# Are the increases reproducible across disjoint subsets of RNA libraries?
# Unit    One 500 bp tile, then one frequency conditional on its DNA and chromatin group
# Inputs  18a,j windows and RNA, 18e sample order and normalization
# Outputs 18_local_rna/tables/tile_per_window.rds and tile_detection.tsv.gz
# From research/R in cleave run   Rscript 18_local_rna/section_18l_tile_detection.R

suppressPackageStartupMessages(library(dplyr))
source("18_local_rna/paired_contrasts.R")
source("18_local_rna/tile_groups.R")
out <- "18_local_rna/tables"
x <- tile_panel(out)
values <- readRDS(file.path(out,"tile_rna.rds"))
meta <- read.delim(file.path(out,"tile_normalization.tsv"))
sf <- meta$size_factor
discovery <- c(1,2,4,6)
verification <- c(3,5,7)
stopifnot(identical(colnames(values$frag),meta$public_name),setequal(c(discovery,verification),1:7),
          !length(intersect(discovery,verification)))

# 18l.1  Track raw detection and scaled abundance separately
# A host-antisense value is undefined outside unique hosts. The count of
# supporting libraries is then zero and the abundance estimate stays missing.
counts <- c("frag","plus_frag","minus_frag","anti_frag","host_frag","junction")
depths <- c("core500","core1000","flank","outward","inward","plus_left500","plus_right500",
            "minus_left500","minus_right500","plus_left250","plus_right250","minus_left250","minus_right250")
measurements <- list()
for (group in c("ctrl","mut")) {
  cols <- if (group == "ctrl") ctrl_col else mut_col
  for (key in counts) {
    n <- values[[key]][,cols]
    measurements[[paste(group,key,"raw",sep = "_")]] <- rowSums(n)
    measurements[[paste(group,key,"nlib",sep = "_")]] <- rowSums(n > 0,na.rm = TRUE)
    measurements[[paste(group,key,"norm",sep = "_")]] <- rowMeans(scaled(n,sf[cols]))
  }
  for (key in depths) {
    measurements[[paste(group,key,sep = "_")]] <- rowMeans(scaled(values[[key]][,cols],sf[cols]))
  }
}

# 18l.2  Look for an increase beyond the flanks and the expected step
# on each RNA strand. A demanding two-arm rule requires outward 250 bp
# coverage in three mutant libraries in addition to repeat core detection.
v <- scaled(values$frag,sf)
d <- as.data.frame(measurements) %>%
  mutate(effect_frag = mut_frag_norm-ctrl_frag_norm,
    logeffect_frag = log2(.5+mut_frag_norm)-log2(.5+ctrl_frag_norm),
    effect_focal = (mut_core1000-ctrl_core1000)-(mut_flank-ctrl_flank),
    effect_outward = (mut_outward-ctrl_outward)-(mut_inward-ctrl_inward),
    effect_plus_step = (mut_plus_right500-ctrl_plus_right500)-(mut_plus_left500-ctrl_plus_left500),
    effect_minus_step = (mut_minus_left500-ctrl_minus_left500)-(mut_minus_right500-ctrl_minus_right500),
    strict_up = do.call(pmin,as.data.frame(v[,mut_col])) > do.call(pmax,as.data.frame(v[,ctrl_col])),
    strict_down = do.call(pmax,as.data.frame(v[,mut_col])) < do.call(pmin,as.data.frame(v[,ctrl_col])),
    n_pair_up = rowSums(v[,mut_col] > v[,ctrl_col]),
    mut_only = ctrl_frag_raw == 0 & mut_frag_raw > 0,zero_both = ctrl_frag_raw == 0 & mut_frag_raw == 0,
    mut_repeat_only = mut_only & mut_frag_raw >= 5 & mut_frag_nlib >= 3,
    ctrl_repeat_only = mut_frag_raw == 0 & ctrl_frag_raw >= 5 & ctrl_frag_nlib >= 3)
positive <- with(d,mut_plus_frag_raw >= 5 & mut_plus_frag_nlib >= 3 &
                    mut_plus_frag_norm >= 1.5*ctrl_plus_frag_norm & effect_plus_step > 0)
negative <- with(d,mut_minus_frag_raw >= 5 & mut_minus_frag_nlib >= 3 &
                    mut_minus_frag_norm >= 1.5*ctrl_minus_frag_norm & effect_minus_step > 0)
d$single_direction <- (positive | negative) & d$effect_focal > 0
d$both_directions <- with(d,positive & negative & effect_focal > 0 &
    mut_plus_right250 >= 1.5*ctrl_plus_right250 & mut_minus_left250 >= 1.5*ctrl_minus_left250 &
    rowSums(values$plus_right250[,mut_col] > 0) >= 3 & rowSums(values$minus_left250[,mut_col] > 0) >= 3)

# 18l.3  Recheck the initial screen in the other three pairs
# The count cutoffs refer to pooled raw mutant fragments. The fold threshold
# uses scaled means with a 0.25 offset, and focality uses linear depth.
screen <- function(fragment,center,flank,pairs,min_fragments,min_libraries,fold) {
  c <- ctrl_col[pairs]
  m <- mut_col[pairs]
  average <- function(x,i) rowMeans(scaled(x[,i,drop = FALSE],sf[i]))
  fc_pass <- average(fragment,m)+.25 >= fold*(average(fragment,c)+.25)
  focal <- (average(center,m)-average(center,c))-(average(flank,m)-average(flank,c))
  selected <- rowSums(fragment[,m]) >= min_fragments & rowSums(fragment[,m] > 0) >= min_libraries &
              fc_pass & focal > 0
  !is.na(selected) & selected
}
d$train_focal <- screen(values$frag,values$core1000,values$flank,discovery,8,3,2)
d$test_focal <- screen(values$frag,values$core1000,values$flank,verification,4,2,1.5)
d$train_anti <- screen(values$anti_frag,values$anti_core1000,values$anti_flank,discovery,8,3,2)
d$test_anti <- screen(values$anti_frag,values$anti_core1000,values$anti_flank,verification,4,2,1.5)
d$train_test_focal <- d$train_focal & d$test_focal
d$train_test_anti <- d$train_anti & d$test_anti
window <- data.frame(x[c("chrom","start","end","context","host_id","host_name","host_strand")],d,row.names = NULL)
saveRDS(window,file.path(out,"tile_per_window.rds"))
primary <- x$gain11 & x$distal & !x$ring_tested & x$flag_both
print(window[primary & d$train_test_focal,c("chrom","start","context","host_name","ctrl_frag_raw","mut_frag_raw")])
print(table(window$train_focal[primary],window$test_focal[primary]))

# 18l.4  Compare detection frequency with the corresponding held-out DNA
# effect. Empty response groups have no conditional mean. Retain each
# split separately because their discovery positions overlap.
subsets <- tile_subsets(x)
flags <- tile_flags(x)
criteria <- c("strict_up","strict_down","mut_only","zero_both","mut_repeat_only","ctrl_repeat_only",
   "single_direction","both_directions","train_focal","test_focal","train_test_focal",
   "train_anti","test_anti","train_test_anti")
prefix <- as.vector(outer(c("ctrl","mut"),counts,paste,sep = "_"))
frequency <- function(index,split) {
  z <- d[index, ]
  n <- as.data.frame(as.list(setNames(colSums(z[criteria]),paste0("n_",criteria))))
  row <- data.frame(n = length(index),detected(z,prefix,"_nlib"),n,
      n_effect_positive = sum(z$effect_frag > 0),n_focal_positive = sum(z$effect_focal > 0),
      n_pair_up_all = sum(z$n_pair_up == 7))
  for (selection in c("zero_both","mut_repeat_only","train_test_focal","train_test_anti","all")) {
    chosen <- if (selection == "all") index else index[z[[selection]]]
    for (kind in c("adult","normal")) {
      effect <- x[[paste0("total_",kind,split)]][chosen]
      row[[paste("DNA",kind,selection,sep = "_")]] <- if (length(effect)) mean(effect) else NA_real_
    }
  }
  row
}
results <- list()
for (fold in c("11","22","12","21")) {
  for (direction in c("gain","loss")) {
    state <- x[[paste0(direction,fold)]]
    for (subset in names(subsets)) {
      for (flag in names(flags)) {
        index <- which(state & subsets[[subset]] & flags[[flag]])
        if (!length(index)) next
        results[[length(results)+1L]] <- data.frame(split = fold,direction,subset,flag,frequency(index,fold))
      }
    }
    cat("Completed",fold,direction,"\n")
  }
}
detection <- bind_rows(results)
print(detection %>% filter(split == "11",subset == "distal_outside_ring",flag == "both") %>%
       select(direction,n,n_zero_both,n_single_direction,n_both_directions,n_train_test_focal,n_train_test_anti))
readr::write_tsv(detection,file.path(out,"tile_detection.tsv.gz"),num_threads = 1)
cat("Saved",nrow(window),"tile measurements and",nrow(detection),"detection summaries to",out,"\n")
