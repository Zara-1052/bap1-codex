# Rscript verification/contacts/check_34y.R
# Recover the source figure's data, point positions, interval endpoints,
# labels, cell counts and independently read back the R PDF labels.
# The figure used decimal inputs with ten significant digits. Allow
# 1e-9 for decimal reductions and placements, each label exactly.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
reticulate::py_run_file("verification/contacts/regional_artists.py")
py <- reticulate::import_main(convert = FALSE)
original <- function(group,table) as.data.table(reticulate::py_to_r(py$source[[group]][[table]]))
fwrite(reticulate::py_to_r(py$history),"verification/contacts/34y_history.tsv",sep = "\t")
loaded <- function(stem) {
    path <- file.path(axis_tables,paste0(stem,".tsv"))
    present <- names(fread(path,nrows = 0))
    fread(path,colClasses = list(character = intersect(present,"label")))
}
figures <- c(cg = "cg_axes",rna = "rna_axes",context = "k36_context")
rendered <- lapply(figures,function(name) {
    file <- file.path("34_regional/figures",paste0(name,".pdf"))
    system2("pdftotext",c(file,"-"),stdout = TRUE)
})
for (name in names(rendered)) {
    stopifnot(any(grepl("Adult cerebellum",rendered[[name]])),any(grepl("Mutant minus control",rendered[[name]])))
}
check_plot <- function(actual,group,table,keys = NULL) {
    prior <- original(group,table)
    if ("label" %in% names(actual)) {
        all_text <- paste(rendered[[group]],collapse = " ")
        labels <- unique(actual$label)
        missing <- labels[!vapply(labels,function(x) grepl(x,all_text,fixed = TRUE),TRUE)]
        if (length(missing)) stop(group," ",table," labels not in the PDF ",paste(missing,collapse = " "))
    }
    check_columns(actual,prior,paste(group,table),keys,tolerance = 1e-9,exact = c("bins","batch","white"))
}
checks <- list()
cells <- loaded("cg_plot_cells")
a <- cells[, .(panel = LETTERS[match(outcome,c("total","hmc","mc"))],row = U_quintile,column = PC_quintile,
    value = change,low = -2.8,high = 2.8,label,bins,white = text == "white")]
checks$cg <- check_plot(a,"cg","cells",c("panel","row","column"))
effects <- loaded("cg_plot_contrasts")
for (key in c("U","P")) {
    q <- effects[predictor == key][order(-y)]
    a <- q[, .(x = contrast,y,low = chrom_low,high = chrom_high,label)]
    tag <- if (key == "U") "D" else "E"
    checks[[tag]] <- check_plot(a,"cg",tag)
}
terms <- loaded("rna_plot_terms")
checks$rna1 <- check_plot(terms[, .(x = delta_q2,y,low = p025,high = p975,label)],"rna","A")
points <- loaded("rna_plot_paired")
means <- loaded("rna_plot_means")
checks$rna2 <- check_plot(points,"rna","pairs",c("mode","sex","batch"))
checks$rna3 <- check_plot(points[order(-y), .(x = diff,y,colour = ifelse(batch == 1L,"#235d91","#bb4929"))],
                          "rna","dots")
checks$rna4 <- check_plot(means[order(-y), .(x = contrast,y,label)],"rna","means")
masked <- loaded("rna_plot_masking")
checks$rna5 <- check_plot(masked[order(-y), .(x = delta_q2,y,low = p025,high = p975,label)],"rna","C")
precision <- loaded("rna_plot_precision")
checks$rna6 <- check_plot(precision[order(-y), .(x = estimate,y,low,high,label)],"rna","D")
cells <- loaded("k36_plot_cells")
a <- cells[, .(panel = LETTERS[match(outcome,c("adult_total_response","all_CAC_diff","adult_gst_response"))],
    row = k,column = u,value = mean,low = -maximum,high = maximum,label,bins = count,white = text == "white")]
checks$context <- check_plot(a,"context","cells",c("panel","row","column"))
points <- loaded("k36_plot_paired")
checks$context2 <- check_plot(points,"context","pairs",c("p","outcome","sex","batch"))
means <- loaded("k36_plot_means")
for (name in c("dots","means")) {
    table <- if (name == "dots") points else means
    table <- table[order(match(outcome,c("mc","hmc","total")),x)]
    checks[[name]] <- check_plot(table,"context",name)
}
balanced <- loaded("k36_plot_balance")
checks$context5 <- check_plot(balanced[order(-y), .(x = estimate,y,low,high,label)],"context","E")
checks$paired1 <- check_axis_table("rna_plot_paired.tsv",c("mode","sex","batch"))
checks$paired2 <- check_axis_table("k36_plot_paired.tsv",c("p","outcome","sex","batch"))
write_comparisons(checks,"34y.tsv")
