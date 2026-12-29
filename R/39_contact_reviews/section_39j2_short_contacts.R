# 39_contact_reviews/section_39j2_short_contacts.R
# Is contact enrichment confined to loop candidates or common to all nearby pairs?
# Unit  an eligible projected loop pixel in each of the twelve libraries
# Inputs  39j1 nominations, 39g2 grid, 32b raw 5 kb bands and 37d2 GW_ICE multipliers
# Outputs  39_contact_reviews/tables/{loop_blocks.tsv.gz,loop_bed/loop_blocks.tsv.gz,
#          short_counts.tsv.gz,short_model_checks.tsv,short_example.tsv}
# Working directory  research/R. Rscript 39_contact_reviews/section_39j2_short_contacts.R

suppressPackageStartupMessages(library(data.table))
source("39_contact_reviews/library_preferences.R")
source("39_contact_reviews/short_contacts.R")
setDTthreads(1L)
out <- "39_contact_reviews/tables"
maps <- readRDS("37_nuclear/tables/lab25_grid.rds")
grid <- readRDS(file.path(out,"grid.rds"))
raw_root <- "32_promoters/tables/maps"
folders <- c(lab = out, bed = file.path(out, "loop_bed"))
candidates <- rbindlist(lapply(folders,function(folder) fread(file.path(folder,"short_candidates.tsv.gz"))), idcol = "version")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
checks <- c("hub","ordinary","hub_joint","ac_top")

# 39j2.1  Inspect a nominated P13 pixel in an adult control ---------------
# The youngest nomination cannot be based on the adult outcome. Each
# collapsed pixel is a 5 by 5 sum on the 5 kb grid, irrespective of the
# candidate's native width or differential test.
one <- candidates[version == "lab" & selection == "P13" & panel == "both_PC"][1L]
position <- CJ(a = 0:4,b = 0:4)
position[, `:=`(i = 5L * one$left + a, j = 5L * one$right + b)]
file <- file.path(raw_root, paste0(review_samples[1L],"_",one$chrom,".rds"))
raw <- readRDS(file)
position[, count := raw[cbind(i+1L,j-i+1L)]]
print(one)
print(dcast(position,a~b,value.var = "count"))
write_precise(cbind(one,position),file.path(out,"short_example.tsv"))

# 39j2.2  Estimate the reference using every eligible short-range pair ----
# Estimate all diagonal means and endpoint preferences before selecting
# the nominated pixels. This independent path also checks four complete
# chromatin panels against the coarsened matrices in 39h2.
by_library <- function(id) {
    tests <- groups <- diagnostics <- list()
    for (ch in autosomes) {
        ids <- which(grid$chrom == ch)
        bins <- grid[ids]
        stopifnot(all(bins$start == (seq_len(nrow(bins)) - 1L)*25000L))
        raw <- readRDS(file.path(raw_root,paste0(id,"_",ch,".rds")))
        pixels <- short_pixels(raw, bins$valid)
        nominated <- candidates[chrom == ch]
        stopifnot(all(pixels$possible[cbind(nominated$left+1L,nominated$right-nominated$left-3L)]))
        for (scheme in c("raw","balanced")) {
            weight <- if (scheme == "raw") rep(1,nrow(bins)) else maps$weights[ids,id]
            fit <- short_expectation(pixels,weight)
            diagnostics[[length(diagnostics)+1L]] <- cbind(sample = id, chrom = ch, scheme = scheme,
                                                           fit$model$diagnostic)
            for (label in checks) {
                use <- bins[[label]][pixels$left] & bins[[label]][pixels$right]
                value <- pixel_sums(fit,pixels$left[use],pixels$right[use])
                tests[[length(tests)+1L]] <- cbind(sample = id, chrom = ch, scheme = scheme, panel = label, value)
            }
            # The two versions may assign different sets of native loops
            # to the same projected contact. Fit the reference only once.
            results <- nominated[, pixel_sums(fit,left+1L,right+1L), keyby = .(version,selection,panel)]
            groups[[length(groups)+1L]] <- cbind(sample = id, scheme = scheme, chrom = ch, results)
        }
    }
    cat("Measured all short pixels in",id,"and both loop versions\n")
    list(blocks = rbindlist(groups), totals = rbindlist(tests), fits = rbindlist(diagnostics))
}
results <- parallel::mclapply(review_samples,by_library,mc.cores = workers,mc.preschedule = FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(review_samples[bad[1L]]," ",results[[bad[1L]]])
blocks <- rbindlist(lapply(results,"[[","blocks"))
print(blocks[version == "lab" & selection == "P13" & scheme == "balanced" & panel == "both_PC",
              .(pairs = sum(n_pairs), observed = sum(observed), conditional = sum(conditional)), by = sample])
for (label in names(folders)) {
    write_precise(blocks[version == label, !"version"], file.path(folders[[label]],"loop_blocks.tsv.gz"))
}
write_precise(rbindlist(lapply(results,"[[","totals")),file.path(out,"short_counts.tsv.gz"))
write_precise(rbindlist(lapply(results,"[[","fits")),file.path(out,"short_model_checks.tsv"))
cat("Saved",nrow(blocks),"loop blocks in",out,"\n")
