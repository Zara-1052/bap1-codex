# 37_nuclear/section_37d1_public_maps.R
# Which public perturbations have comparable 25 kb contact maps?
# Unit  a released age-by-treatment aggregate, with the original sequencing set label
# Inputs  37a series inventory and retained GSE339018 25 kb Coolers
# Outputs  37_nuclear/tables/public_maps.tsv
# Working directory  research/R. Rscript 37_nuclear/section_37d1_public_maps.R

suppressPackageStartupMessages(library(data.table))
source("32_promoters/cooler.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
converted <- Sys.getenv("GSE339018_COOL", "/data2/codex/work/retained/nuclear/hic")
original <- Sys.getenv("GSE339018_HIC", "")
hictk <- file.path(Sys.getenv("HICTK_PREFIX", "/home/ubuntu/miniconda3/envs/hictk"), "bin/hictk")
series <- fread(file.path(out, "series_sources.tsv"))
labels <- c("d8_ctrl_m6", "d8_etv1KD", "d14_ctrl_NovaXP_setA", "d14_etv1KD_NovaXP_setA",
            "d8_brd4KD", "d8_top1-2bKD", "d14_brd4KD_NovaXP_setB")
external <- data.table(sample = labels, name = paste0("GSE339018_", labels, ".allValidPairs.hic"))
sources <- series[key == "GSE339018"][external, on = "name"]
stopifnot(nrow(sources) == length(labels), !anyNA(sources$source),
          all(sources$source == paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE339nnn/GSE339018/suppl/", sources$name)))

# 37d1.1  Retain the exact conversion step if the original .hic files return
# The discovery project released all seven .hic files after conversion.
# When provided, convert into a new destination, leaving prior maps intact.
convert_map <- function(src, dest) {
    stopifnot(file.exists(src), !file.exists(dest), identical(readBin(src, "raw", 4L), as.raw(c(72, 73, 67, 0))))
    resolutions <- system2(hictk, c("dump", shQuote(src), "--table", "resolutions"), stdout = TRUE)
    stopifnot("25000" %in% unlist(strsplit(resolutions, "[[:space:]]+")))
    for (args in list(c("dump", src, "--table", "normalizations", "--resolution", "25000"),
                      c("validate", src),
                      c("convert", src, dest, "-r", "25000", "--tmpdir", tempdir()),
                      c("validate", dest, "--validate-index", "--validate-pixels"))) {
        cat(hictk, paste(args, collapse = " "), "\n")
        stopifnot(system2(hictk, shQuote(args)) == 0L)
    }
}
if (nzchar(original)) {
    converted <- file.path(out, "converted")
    dir.create(converted, showWarnings = FALSE)
    for (i in seq_len(nrow(sources))) {
        convert_map(file.path(original, sources$name[i]), file.path(converted, paste0(sources$sample[i], ".25000.cool")))
    }
}

# 37d1.2  Record the first available maps without replacing missing material
# Each map is a merged sample, without independent biological replicates.
map_record <- function(f) {
    map <- open_cooler(f)
    on.exit(map$close())
    index <- cooler_index(map, 25000L)
    fields <- unlist(reticulate::py_to_r(reticulate::import_builtins(convert = FALSE)$list(map[["bins"]]$keys())))
    stopifnot("KR" %in% fields, index$total > 0L)
    data.table(file = f, resolution = 25000L, records = tail(index$first_pixel, 1L), total = index$total,
               bins = paste(fields, collapse = "|"), size = file.size(f),
               sha256 = digest::digest(file = f, algo = "sha256"))
}
maps <- rbindlist(lapply(sources$sample, function(id) map_record(file.path(converted, paste0(id, ".25000.cool")))))
maps <- cbind(sources[, .(sample, name, source)], maps)
maps[, started_with := if (nzchar(original)) "hic" else "converted_Cooler"]
print(maps[, .(sample, records, total, bins, started_with)])
fwrite(maps, file.path(out, "public_maps.tsv"), sep = "\t")
cat("Saved accession links and map identities in", out, "\n")
