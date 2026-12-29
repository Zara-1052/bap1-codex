# Rscript verification/contacts/check_92g.R
source("verification/contacts/compare.R")
p <- "92_provenance/tables/mixed"
ref <- "../reviews/opus_audit/code_main"
counts <- fread(file.path(p,"library_counts.tsv"),colClasses=list(character="date"))
effects <- fread(file.path(p,"date_effects.tsv"),colClasses=list(character="date"))
targets <- c("shared_bin","shared_base")
checks <- list()
for (id in targets) {
    tag <- if (id=="shared_bin") "results/bivalent_definition" else "verify/results/me3_only_peaklevel"
    old <- fread(file.path(ref,paste0(tag,"_counts.tsv")),colClasses=list(character="date"))
    prior <- fread(file.path(ref,paste0(tag,"_effects.tsv")),colClasses=list(character="date"))
    if (id=="shared_bin") {
        setnames(old,"me3_mixedpeak","me3_mixedpart")
        setnames(prior,c("me3_only_bin_level","me3_only_peak_level","mixed_part"),
                       c("me3_only","me3_pure","me3_mixedpart"))
    } else setnames(old,"lib","name")
    checks[[id]] <- check_columns(counts[rule==id],old,paste(id,"all counts"),keys="name")
    # Equivalent double-precision log differences, allowing for library
    # summation order and the text round trip. Keys and signs are exact.
    checks[[paste0(id,"_date")]] <- check_columns(effects[rule==id],prior,paste(id,"date effects"),
                                                  keys="date",tolerance=1e-13)
    for (col in setdiff(names(prior),"date")) {
        stopifnot(all(sign(effects[rule==id][match(prior$date,date)][[col]])==sign(prior[[col]])))
    }
}
area <- fread(file.path(p,"territory.tsv"))
peaks <- fread(file.path(p,"peaks.tsv.gz"))
checks$area <- check_columns(area[,lapply(.SD,sum),.SDcols=patterns("_bp$")],
          data.table(me3_only_bp=41373450,bivalent_bp=1918050,shared_bin_bp=5291700,
                     shared_base_bp=5282400),"shared territory")
checks$peaks <- check_columns(peaks[,.(n=.N,mixed=sum(shared_bp))],data.table(n=15091,mixed=1707),
                              "bp-level peaks")
fractions <- fread(file.path(p,"control_fractions.tsv"))
checks$fractions <- check_columns(data.table(broad=round(fractions[rule=="shared_bin",equal_libraries],4),
     exact=round(fractions[rule=="shared_base",pooled],4)),data.table(broad=.1801,exact=.1792),
     "reported control fractions")
write_comparisons(checks,"92g.tsv")
