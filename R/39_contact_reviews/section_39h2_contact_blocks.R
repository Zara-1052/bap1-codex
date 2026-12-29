# 39_contact_reviews/section_39h2_contact_blocks.R
# Do strong-mark pairs change beyond their available contact opportunities?
# Unit  a fixed chromatin panel on one chromosome or one chromosome pair in a library
# Inputs  39g2 grid, 37c 25 kb Coolers and 37d2 genome-wide ICE weights
# Outputs  39_contact_reviews/tables/panel_blocks/{sample}_{blocks.tsv.gz,
#          fits.tsv,cis.rds,verify.tsv} and panel_libraries.tsv
# Working directory  research/R. Rscript 39_contact_reviews/section_39h2_contact_blocks.R

suppressPackageStartupMessages(library(data.table))
source("39_contact_reviews/histone_panels.R")
source("39_contact_reviews/contact_blocks.R")
setDTthreads(1L)
out <- "39_contact_reviews/tables"
folder <- file.path(out,"panel_blocks")
dir.create(folder, showWarnings = FALSE)
grid <- readRDS(file.path(out, "grid.rds"))
support <- fread(file.path(out, "support.tsv"))
maps <- readRDS("37_nuclear/tables/lab25_grid.rds")
sources <- fread("37_nuclear/tables/lab25.tsv")
depth <- fread("37_nuclear/tables/lab25_depth.tsv")
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "1"))
requested <- strsplit(Sys.getenv("HIC_PANEL_MAPS",""), ",", fixed = TRUE)[[1]]
sources[, id := paste(age,sample,sep = "_")]
ids <- paste(rep(c("adult","P13"),each = 6L),rep(c("ctrl","mut"),each = 3L),
             paste0("M",1:3),sep = "_")
stopifnot(setequal(ids, sources$id), !anyDuplicated(sources$id))
if (!length(requested)) requested <- ids
stopifnot(all(requested %in% ids), !anyDuplicated(requested))

# 39h2.1  Each valid pixel can contribute to several control panels --------
# Group identical sets of labels to count them once. Keep an additional
# panel containing all valid bins as a conservation check.
fields <- c(panel_names,"valid")
target <- as.matrix(grid[, ..fields])
coding <- panel_codes(target)
stopifnot(all(target == coding$labels[coding$code, ]))
print(grid[hub == TRUE][1:4, .(chrom, start, hub_local, hub_joint, hub_ring)])
cat(nrow(coding$labels), "unique sets of control labels in", nrow(grid), "bins\n")

# 39h2.2  Within each map compute three totals for the same selected pairs -
# Observed O is the sum of reads. U uses the mean of all valid pairs at
# that separation. M additionally preserves each endpoint's total within
# the band. For trans, both expectations use the other chromosome.
# Inspect cis_block() and conditional_fit() to follow the actual sums.
results <- parallel::mclapply(requested, function(id) {
    measure_library(id, sources, maps, target, coding, support, folder)
}, mc.cores = workers, mc.preschedule = FALSE)
bad <- which(!vapply(results, is.data.frame, TRUE))
if (length(bad)) stop("Failed map ", requested[bad[1L]], " ", results[[bad[1L]]])
audit <- rbindlist(results)
prior <- depth[match(audit$sample,sample)]
stopifnot(all(audit$count == prior$total), all(audit$cis == prior$cis), all(audit$nnz == prior$pixels))
print(audit)
if (identical(requested,ids)) write_precise(audit, file.path(out, "panel_libraries.tsv"))
cat("Saved chromosome blocks and fitted margins for", nrow(audit), "libraries in", folder, "\n")
