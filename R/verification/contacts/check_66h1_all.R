# Rscript verification/contacts/check_66h1_all.R
# Disjoint chromosome ranges from the exact pairwise recount.
source("verification/contacts/compare.R")
folder <- "verification/contacts"
single <- file.path(folder,"66h1.tsv")
tags <- c("chr19_1","chr1_1",paste0("batch",1:4,"_1"))
pieces <- file.path(folder,paste0("66h1_",tags,".tsv"))
d <- if (file.exists(single)) fread(single) else rbindlist(lapply(pieces, fread))
stopifnot(nrow(d) == 19L*4L*7L*7L, !anyDuplicated(d,by=c("stage","field")),
          all(d$different == 0), all(d$failures == 0))
d[, chr := sub(" .*","",stage)]
period <- d[, .(rows = unique(n), fields = .N, largest = max(max_abs)), by = chr]
stopifnot(nrow(period) == 19L, sum(period$rows) == 454248L)
checks <- rbindlist(lapply(paste0("66_noncg/paired/chr",1:19,"_probes.tsv"),fread))
stopifnot(nrow(checks) == 2736L, max(checks$max_error) <= 1e-7)
print(checks[, .(direct = .N, largest = max(max_error)), by = method])
print(period)
write_precise(period,file.path(folder,"66h1_pairs.tsv"))
