# 15_cell_identity/locus_contrasts.R
# Library-level effects at one locus. See 15i for input identities.
source("20_fragments/library_contrasts.R")
source("shared/measurements.R")
locus_tracks <- read.delim("02_chromatin_signals/tables/individual_tracks.tsv",check.names = FALSE)
locus_tracks <- locus_tracks[locus_tracks$role == "primary" & locus_tracks$mark %in% c("ub","me3","ac","atac"), ]
chemistry <- readRDS("01_measurements/tables/library_qc.rds")
chemistry <- as.data.frame(chemistry)[c("sample_id","stage","condition","batch","sex")]
stopifnot(nrow(chemistry) == 16L, !anyDuplicated(locus_tracks$track))
# Handle constant windows as descriptive measurements. No t or permutation
# test is attached to an endpoint with no observed variability.
library_shift <- function(y,mutant,groups) {
  if (all(y == y[1])) return(data.frame(wt = y[1],mut = y[1],delta = 0,
                                        n_ctrl = sum(!mutant),n_mut = sum(mutant)))
  as.data.frame(contrast_libraries(y,mutant,groups))
}
# Return separate effects for each mark and stage. Normalized chromatin
# intensity is comparable within a mark. Each library contributes once.
chromatin_effect <- function(value,track_table = locus_tracks) {
  stopifnot(length(value) == nrow(track_table),all(is.finite(value)))
  conditions <- unique(track_table[c("stage","mark")])
  conditions <- conditions[order(conditions$stage,conditions$mark,method = "radix"), ]
  dplyr::bind_rows(lapply(seq_len(nrow(conditions)),function(i) {
    key <- conditions[i, ]
    use <- track_table$stage == key$stage & track_table$mark == key$mark
    data.frame(key, library_shift(value[use],track_table$condition[use] == "mut",track_table$batch[use]),
               row.names = NULL)
  }))
}
# An n-by-2 DNA matrix has one row per library and two columns, then a
# third derived total. The values passed here are percentages.
dna_effect <- function(percent) {
  stopifnot(nrow(percent) == nrow(chemistry),ncol(percent) == 2L)
  y <- cbind(mc = percent[,1],hmc = percent[,2],total = rowSums(percent))
  records <- rows <- list()
  for (age in c("P12","adult")) for (mark in colnames(y)) {
    use <- chemistry$stage == age
    m <- chemistry[use, ]
    records[[length(records)+1L]] <- data.frame(m,mark,value = y[use,mark])
    fit <- library_shift(y[use,mark],m$condition == "mutant",paste(m$sex,m$batch,sep = "_"))
    rows[[length(rows)+1L]] <- data.frame(stage = age,mark,fit)
  }
  list(libraries = dplyr::bind_rows(records),effects = dplyr::bind_rows(rows))
}
dna_matrix <- function(region) {
  mc <- paste0(chemistry$sample_id,"_mc")
  hmc <- paste0(chemistry$sample_id,"_hmc")
  stopifnot(nrow(region) == 1L)
  cbind(mc = as.numeric(region[,mc]),hmc = as.numeric(region[,hmc])) * 100
}
age_interaction <- function(fits) {
  keys <- unique(fits[c("region","mark")])
  keys <- keys[order(keys$region,keys$mark,method = "radix"), ]
  dplyr::bind_rows(lapply(seq_len(nrow(keys)),function(i) {
    rows <- fits[fits$region == keys$region[i] & fits$mark == keys$mark[i], ]
    stopifnot(nrow(rows) == 2L,setequal(rows$stage,c("P12","adult")))
    estimates <- compare_ages(rows[rows$stage == "P12", ],rows[rows$stage == "adult", ])
    data.frame(keys[i, ],estimates,row.names = NULL)
  }))
}
