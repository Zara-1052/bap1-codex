# Inspect earlier and final artist values independently of the R table.
source("verification/contacts/synthesis_contact_checks.R")
source("shared/formats.R")
reticulate::source_python("verification/contacts/preference_artists.py")
points <- fread(file.path(output,"preference_points.tsv"))
means <- fread(file.path(output,"preference_means.tsv"))
intervals <- fread(file.path(output,"preference_intervals.tsv"))
tests <- list()
for (d in list(points,means)) {
    d[, `:=`(band_id = match(band,c("short","middle","long","trans")) - 1L,
             condition = as.integer(genotype == "mut"))]
}
points[, replicate := as.integer(sub("^.*_M", "", sample)) - 1L]
lab <- intervals[version == "lab"]
lab[, number := seq_len(.N) - 1L, by = panel]
id <- c("age","band_id","condition")
tests$points <- check_columns(points,final$points,"all library positions",c(id,"replicate"),tolerance = 1e-10)
tests$means <- check_columns(means,final$means,"log2 center positions",id,tolerance = 1e-10)
tests$intervals <- check_columns(lab,final$effects,"adult intervals",c("panel","number"),tolerance = 1e-9)
for (name in c("bed","lab")) {
    pdf <- if (name == "lab") "preference_original.pdf" else "preference.pdf"
    path <- file.path("39_contact_reviews/figures",pdf)
    text <- gsub("[[:space:]]+"," ",paste(system2("pdftotext",c("-layout",path,"-"),stdout = TRUE),collapse = " "))
    labels <- intervals[version == name,label]
    expected <- c(labels,if (name == "bed") "439 pairs" else "437 pairs",
         "305 pairs","224 bins","430 bins","8,179 bins","Control","Bap1 mutant")
    stopifnot(all(vapply(expected,function(key) grepl(key,text,fixed = TRUE),TRUE)))
}
write_comparisons(tests,"39n.tsv")
