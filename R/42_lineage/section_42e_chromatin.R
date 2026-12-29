# 42_lineage/section_42e_chromatin.R
# Does the genotype shift differ between differentiation and later maturation?
# Unit: a ratio or rank difference within one chromatin library.
# Inputs: 02a track and batch labels, 42b marker classes, 42d signal windows.
# Outputs: 42_lineage/tables/{chromatin_libraries,chromatin_effects}.tsv.gz
# and state_sets.rds with the row indices for each sensitivity analysis.
# Working directory: research/R
# Rscript 42_lineage/section_42e_chromatin.R

suppressPackageStartupMessages(library(dplyr))
source("shared/age_effects.R")
source("shared/precision.R")
source("42_lineage/states.R")
tables <- "42_lineage/tables"
tracks <- primary_tracks()
sites <- readRDS(file.path(tables,"anchors.rds"))
data.table::setDTthreads(2)
read_signal <- function(window) {
  x <- readRDS(file.path(tables,paste0(window,".rds")))
  stopifnot(all(x$index_anchor == seq_len(nrow(sites)) - 1L))
  as.matrix(x[tracks$track])
}

# 1. At P4–7, compare mature and progenitor sites. Within the mature
# lineage, compare P14 to P4–7. The same P12 library can favor one
# numerator and disfavor the other relative to controls.
sets <- state_sets(sites)
saveRDS(sets, file.path(tables,"state_sets.rds"))
signal <- read_signal("near")
p12 <- which(tracks$stage == "P12" & tracks$mark == "ac")
state_mean <- function(label) colMeans(signal[sets$primary[[label]], p12, drop = FALSE])
p4_diff <- log2(state_mean(mature7) / state_mean(progenitor))
later <- log2(state_mean(mature14) / state_mean(mature7))
print(data.frame(track = tracks$track[p12], p4_diff, later))
print(contrast_libraries(cbind(p4_diff, later), tracks$condition[p12] == "mut", tracks$batch[p12]))

# 2. Rank against all autosomal sites in each library, including unassigned
# elements. As a separate test remove the 2,001–10,000 bp background.
rank_pp <- apply(signal, 2, rank) * 100 / nrow(signal)
background <- (20001 * read_signal("regional") - 4001 * read_signal("local")) / 16000
stopifnot(min(background) > -1e-5)
summarise_state <- function(i) {
  data.frame(n = length(i), track = tracks$track, mean = colMeans(signal[i, ]),
             distal_background = colMeans(background[i, ]), rank = colMeans(rank_pp[i, ]),
             row.names = NULL)
}

# 3. Keep the all-distal denominator fixed at the full primary set even in
# subset analyses. It includes unassigned sites and the numerator itself.
averages <- list()
for (name in names(sets)) {
  groups <- c(sets[[name]], list(all_distal = which(sites$primary)))
  averages[[name]] <- bind_rows(lapply(groups, summarise_state), .id = "ref_type")
}
libraries <- bind_rows(averages, .id = "subset") %>%
  left_join(select(tracks, track,stage,condition,batch,mark), by = "track", relationship = "many-to-one")
stopifnot(all(libraries$mean > 0), all(libraries$distal_background > 0))
write_precise(libraries, file.path(tables,"chromatin_libraries.tsv.gz"))

# 4. Compare the specified states and normalize each one to all distal sites.
# For two subsets, ask whether signal range or broad background suffice.
compare_states <- function(name, group_means) {
  states <- names(sets[[name]])
  hypotheses <- bind_rows(pairs, data.frame(first = states, second = "all_distal")) %>%
    filter(first %in% states, second %in% c(states, "all_distal"))
  means <- split(group_means, group_means$ref_type)
  compare_pair <- function(i) {
    numerator <- hypotheses$first[i]
    denominator <- hypotheses$second[i]
    a <- means[[numerator]]
    b <- means[[denominator]]
    stopifnot(identical(a$track, tracks$track), identical(b$track, tracks$track))
    scores <- list(ratio = log2(a$mean / b$mean))
    if (name %in% c("primary","apart_from_frank")) {
      scores$rank <- a$rank - b$rank
      scores$local_enrichment <- log2((a$mean / a$distal_background) / (b$mean / b$distal_background))
    }
    data.frame(subset = name, numerator, denominator, n1 = a$n[1], n0 = b$n[1],
               method = names(scores), score = I(unname(scores)))
  }
  bind_rows(lapply(seq_len(nrow(hypotheses)), compare_pair))
}
comparisons <- bind_rows(lapply(names(sets), function(name) compare_states(name, averages[[name]])))
scores <- do.call(cbind, comparisons$score)
rownames(scores) <- tracks$track
fitted <- track_effects(scores, tracks)
index <- rep(seq_len(nrow(comparisons)), length.out = nrow(fitted))
effects <- bind_cols(select(comparisons,-score)[index, ], fitted)
print(effects %>% filter(subset == "primary", method == "ratio", mark == "ac",
                         denominator %in% postnatal) %>% select(numerator,denominator,age,n1,n0,delta,lo,hi))
write_precise(effects, file.path(tables,"chromatin_effects.tsv.gz"))
cat(nrow(effects), "estimates including age differences in", tables, "\n")
