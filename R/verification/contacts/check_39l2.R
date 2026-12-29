source("verification/contacts/synthesis_contact_checks.R")
tests <- list()
for (version in c("original","new")) {
    path <- if (version == "original") file.path(review,"results") else output
    panels <- fread(file.path(path,"contrasts.tsv"))[scheme == "balanced" & comparison %in% c("adult","P13") &
               band %in% c("short","middle","long","trans") & !grepl("minus",panel)]
    loops <- fread(file.path(path,"short_loops.tsv"))[scheme == "balanced" & panel == "both_PC" & comparison == "adult"]
    marks <- fread(file.path(path,"marks.tsv"))[quantity == "value"]
    expected <- list(panel = panels, loop = loops, mark = marks)
    for (key in names(expected)) {
        input <- fread(file.path(output,paste0("recount_",key,"_effects.tsv")))
        labels <- setdiff(names(input),c("delta","delta_log2"))
        tests[[paste(version,key)]] <- check_columns(input,expected[[key]],paste(version,key),
                labels, fields = names(input),tolerance = 1e-9, relative = 1e-9)
    }
}
write_comparisons(tests,"39l2.tsv")
