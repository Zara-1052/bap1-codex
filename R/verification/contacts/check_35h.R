# Rscript verification/contacts/check_35h.R
# Both original plot releases are extracted without writes. Numerical
# geometry must agree within 1e-9 and all displayed estimates exactly.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
reticulate::py_run_file("verification/contacts/partner_artists.py")
py <- reticulate::import_main(convert = FALSE)
ref <- function(name) as.data.table(reticulate::py_to_r(py$current[[name]]))
out <- "35_partners/tables"
panels <- c(A = "closer",B = "covariance",C = "promoters")
rows <- rbindlist(lapply(panels,function(id) {
    x <- fread(file.path(out,paste0("plot_",id,".tsv")),colClasses = c(label = "character"))
    x[, .(x,y,low,high,label)]
}),idcol = "panel")
current <- ref("ranges")
prior <- as.data.table(reticulate::py_to_r(py$old[["ranges"]]))
layout <- cbind(current,initial_y = prior$y)
write_precise(layout,"verification/contacts/35h_positions.tsv")
for (x in list(rows,current)) x[, rank := frank(-y,ties.method = "first"),by = panel]
plotted <- paste(system2("pdftotext",c("35_partners/figures/physical_partners.pdf","-"),stdout = TRUE),collapse = " ")
stopifnot(nrow(rows) == 38L, all(vapply(rows$label,function(x) grepl(x,plotted,fixed = TRUE),TRUE)),
          grepl("84,721",plotted,fixed = TRUE),grepl("1,031",plotted,fixed = TRUE))
checks <- list(ranges = check_columns(rows,current,"positions and labels",c("panel","rank"),tolerance = 1e-9),
    libraries = check_columns(fread(file.path(out,"plot_libraries.tsv")),ref("points"),"library points",
                             c("sample","quintile"),tolerance = 1e-9),
    means = check_columns(fread(file.path(out,"plot_library_means.tsv")),ref("means"),"means",
                          c("group","quintile"),tolerance = 1e-9))
write_comparisons(checks,"35h.tsv")
