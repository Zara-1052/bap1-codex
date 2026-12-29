# 36_architecture/section_36b1_granule_cells.R
# Which normal granule nuclei define the P14 to P56 change?
# Unit  a passing mouse cerebellar nucleus, with its study batch
# Inputs  Tan mouse preparation notes in Table S2 and cell labels in Table S4
# Outputs  36_architecture/tables/{animals.tsv,cells.tsv.gz,cells.rds,
#          public_design.tsv,excluded_cells.tsv.gz}
# Working directory  research/R. Rscript 36_architecture/section_36b1_granule_cells.R

suppressPackageStartupMessages({ library(data.table); library(readxl) })
source("shared/precision.R")
setDTthreads(1L)
out <- "36_architecture/tables"
root <- Sys.getenv("NUCLEAR_SOURCES", "/data2/codex/work/downloads/nuclear")
study <- function(number) file.path(root, paste0("NIHMS1985639-supplement-Table_S", number, ".xlsx"))

# 36b1.1  Read the preparation notes before counting independent units ----
# S2 has two header rows. The P14 and P56 preparations each pool two mice.
# The S4 cell count cannot be used as the number of animals.
preparations <- as.data.table(read_xlsx(study(2L), skip = 1, trim_ws = FALSE, guess_max = 50000))
animals <- preparations[startsWith(`experiment name`, "dipc-mouse-cerebellum")]
print(animals[grepl("p014|p056", `experiment name`), .(`experiment name`, `sample information`)])
all_cells <- as.data.table(read_xlsx(study(4L), guess_max = 50000))
cerebellum <- all_cells[species == "mouse" & `brain region` == "cerebellum"]
stopifnot(nrow(cerebellum) == 6432L, !anyDuplicated(cerebellum[["cell name"]]),
          startsWith(names(cerebellum)[13], "% of intra"))
observed <- cerebellum[, c(1,4,6,7,10:14), with = FALSE]
setnames(observed, c("id","pairs","cis_pct","qc","strain","age","xa","ultra","cell"))
excluded <- observed[qc != "pass" | is.na(qc)]
cells <- observed[qc == "pass"]
print(observed[, .N, by = qc])
stopifnot(nrow(cells) + nrow(excluded) == nrow(observed), nrow(cells) == 6005L)

# 36b1.2  Use chronological age within the granule class -------------------
# Structural stages S1–S5 depend on the same contact data. They supply
# alternative comparisons only. The XA threshold separates sex proxies in
# two-mouse pools, with uncertainty near the boundary.
types <- c("astrocyte" = "Ast", "mature oligodendrocyte" = "Olig",
           "molecular layer interneuron" = "MLI", "Purkinje cell stage S1" = "PC1",
           "Purkinje cell stage S2" = "PC2", "forebrain neuron stage S1" = "FN1",
           "forebrain neuron stage S2" = "FN2", "oligodendrocyte progenitor" = "OPC",
           "microglia" = "Mic")
cells[, type := sub("cerebellar granule cell stage ", "", cell, fixed = TRUE)]
cells[cell %in% names(types), type := unname(types[cell])]
cells[, gc := grepl("^S[1-5]$", type)]
cells[, batch := sub("^.*cerebellum-(.*)_cell.*$", "\\1", id)]
cells[, cohort := fcase(endsWith(batch, "f1hybrid"), "F", endsWith(batch, "diverse"), "D",
                         endsWith(batch, "purkinje"), "V", default = "B")]
cells[, strain := trimws(strain)]
stopifnot(all(cells[cohort == "B", strain] == "C57BL/6J"))
cells[, sex_proxy := ifelse(xa < 0.7, "L", "H")]
cells[, pool := ifelse(gc, paste0(cohort, as.integer(age)), paste0(type, ifelse(age < 21, "y", "m")))]
cells[pool %in% c("B14","B56","F14","F56"), pool := paste0(pool, sex_proxy)]
print(cells[gc & age %in% c(14,56), .(n = .N, contacts = sum(pairs)), by = .(cohort, pool, age)])
print(cells[cohort == "D", .N, by = strain])

# 36b1.3  Describe each pool on the original scale ------------------------
# S4 labels the ultra-long column with a percent sign, but records a
# fraction. Retain the deposited values and the number of observed pairs.
design <- cells[, .(n = .N, mean = mean(ultra), sd = sd(ultra), pairs = sum(pairs)),
                by = .(pool, age, type, strain)]
setorder(design, pool, age, type, strain)
stopifnot(all(cells$ultra >= 0 & cells$ultra <= 1))
saveRDS(cells, file.path(out, "cells.rds"))
write_precise(animals, file.path(out, "animals.tsv"))
write_precise(cells, file.path(out, "cells.tsv.gz"))
write_precise(excluded, file.path(out, "excluded_cells.tsv.gz"))
write_precise(design, file.path(out, "public_design.tsv"))
cat("Saved", nrow(cells), "passing cells and", nrow(excluded), "exclusions in", out, "\n")
