# Rscript verification/contacts/check_35d3.R
# Exact counts, unweighted wins, signs and interval decisions. Weighted
# products use independent double sums. Allow 1e-9 plus printed precision
# for aggregate statistics and 1e-11 plus printed precision for normalized
# quantities. Verify all per-chromosome numerators before the main table.
source("verification/contacts/axis_comparison.R")
source("35_partners/partner_choice.R")
out <- "35_partners/tables"
selected <- strsplit(Sys.getenv("CHOICE_PANELS",paste(panels$tag,collapse = ",")),",",fixed = TRUE)[[1]]
checks <- list()
for (name in selected) {
    chrom_file <- paste0("choice_chrom_",name,".tsv.gz")
    file <- paste0("choice_",name,".tsv")
    checks[[name]] <- check_axis_table(chrom_file,c("chrom","subset","outcome"),
        exact = c("triples","anchors","wins"),tolerance = 1e-9,folder = out,signs = "sum_benefit")
    checks[[file]] <- check_axis_table(file,c("subset","outcome"),
        exact = c("chromosomes","triples","anchors","chrom_better"),tolerance = 1e-11,folder = out,
        signs = c("mae_saved","mae_low","mae_high"))
    source <- fread(file.path(axis_prior,file))
    current <- fread(file.path(out,file))
    labels <- function(x) x[, .(subset,outcome,point = sign(win_fraction - .5),
            low = sign(win_low - .5),high = sign(win_high - .5))]
    checks[[paste(name,"sign")]] <- check_columns(labels(current),labels(source),paste(name,"win signs"),c("subset","outcome"))
    # The alternate RNA TSS convention has identical membership here.
    genes <- fread(file.path(out,"rna_assignments.tsv.gz"))
    stopifnot(all(genes$first_base == genes$boundary),all(genes$boundary_eligible == genes$first_base_eligible))
}
suffix <- if (length(selected) == nrow(panels)) "" else paste0("_",selected[1L])
write_comparisons(checks,paste0("35d3",suffix,".tsv"))
