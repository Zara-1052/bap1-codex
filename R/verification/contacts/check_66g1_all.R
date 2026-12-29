# Rscript verification/contacts/check_66g1_all.R
# Reconcile the grouped panel checks and the 100 direct probes per chromosome.
source("verification/contacts/compare.R")
folder <- "verification/contacts"
single <- file.path(folder,"66g1.tsv")
tags <- c("chr19_1","chr1_1",paste0("batch",1:4,"_1"))
checks <- if (file.exists(single)) fread(single) else
    rbindlist(lapply(file.path(folder,paste0("66g1_",tags,".tsv")), fread))
stopifnot(!anyDuplicated(checks,by = c("stage","field")), nrow(checks) == 338L * 19L,
          setequal(checks$stage, paste0("chr",1:19)), all(checks$max_abs == 0), all(checks$failures == 0L))
summary <- checks[, .(n = unique(n), columns = .N, maximum = max(max_abs)), by = stage]
probes <- rbindlist(lapply(paste0("66_noncg/panel/chr",1:19,"_probes.tsv"), fread))
stopifnot(nrow(probes) == 1900L, !anyDuplicated(probes, by = c("chrom","row")),
          all(probes$n_gc == probes$counted_gc), all(probes$cac == probes$counted_cac))
print(summary)
cat(sum(summary$n), "measured rows and", nrow(probes), "direct probes\n")
write_precise(summary,file.path(folder,"66g1_signal_panels.tsv"))
