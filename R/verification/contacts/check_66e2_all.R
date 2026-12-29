# Rscript verification/contacts/check_66e2_all.R
# Check completeness of the grouped full-array tests and direct probes.
source("verification/contacts/compare.R")
source("66_noncg/pilot_measurements.R")
out <- "verification/contacts"
single <- file.path(out,"66e2_arrays.tsv")
parts <- paste0("66e2_arrays_",c("chr1_1","chr19_3",paste0("batch",1:4,"_1")),".tsv")
d <- if (file.exists(single)) fread(single) else rbindlist(lapply(file.path(out,parts),fread))
stopifnot(!anyDuplicated(d, by = c("chr","track","stat","zone")), all(d$different == 0L),
   nrow(d) == 19L * 8L * 2L * 10L, setequal(d$chr, paste0("chr",1:19)),
   setequal(d$zone,c(all_zones,"tiles")), setequal(d$track,pilot_tracks), setequal(d$stat,c("n","m")))
probes <- rbindlist(lapply(paste0("66_noncg/windows/chr",1:19,"_checks.tsv"), fread))
stopifnot(!anyDuplicated(probes, by = c("chr","track","draw")), nrow(probes) == 6080L,
          max(probes$max_error) <= 1e-7)
print(d[, .(n = sum(as.numeric(n)), maximum = max(max_abs), different = sum(different)), by = stat])
print(probes[, .(direct = .N, largest_error = max(max_error))])
write_precise(d, file.path(out,"66e2_all_windows.tsv"))
cat("Saved the checks for all windows and all tiles in 66e2_all_windows.tsv\n")
