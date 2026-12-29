# Rscript verification/contacts/check_33l.R
# Recover each original SVG dot with its data coordinates. Six decimal
# point locations imply 2e-6 printer points for frame and value rounding.
source("verification/contacts/compare.R")
library(xml2)
out <- "33_compartments/tables"
root <- "../investigations/contacts"
input <- function(name) fread(file.path(out, paste0("switch_plot_", name, ".tsv")))
d <- input("libraries")
gene <- input("genes")
rna <- input("adult_rna")
document <- read_xml(file.path(root, "figures/compartment_development.svg"))
get_by_id <- function(id) xml_find_first(document, paste0("//*[@id='", id, "']"))
attr_num <- function(node, name) as.numeric(xml_attr(node, name))
frames <- xml_find_all(document, "//*[local-name()='clipPath']/*[local-name()='rect']")
stopifnot(length(frames) == 5L)
observed <- function(k) {
    node <- get_by_id(paste0("PathCollection_", k))
    use <- xml_find_all(node, ".//*[local-name()='use']")
    data.table(x = attr_num(use, "x"), y = attr_num(use, "y"))
}
project <- function(frame, x, y, xlim, ylim) {
    node <- frames[[frame]]
    data.table(x = attr_num(node, "x") + (x - xlim[1]) * attr_num(node, "width") / diff(xlim),
               y = attr_num(node, "y") + (ylim[2] - y) * attr_num(node, "height") / diff(ylim))
}
checks <- list(check_columns(d, fread(file.path(root, "results/switch_plot_libraries.tsv")),
             "original trajectory table", c("selection","age","genotype","replicate"),
             tolerance = 1e-10, relative = 5e-10))
k <- 0L
for (p in 1:3) {
    selected <- c("all","higher","rest")[p]
    for (g in c("ctrl","mut")) for (a in c("young","adult")) {
        k <- k + 1L
        v <- d[selection == selected & genotype == g & age == a][order(replicate)]
        x <- project(p, v$position, v$mean_PC1, c(-.28,1.33), c(-.72,.98))
        checks[[paste0("A-C", k)]] <- check_columns(x, observed(k), paste("trajectory",selected,g,a), tolerance = 2e-6)
    }
}
bounds <- range(gene$adult_change)
bounds <- bounds + c(-.05, .05) * diff(bounds)
subsets <- list(!gene$in_A, gene$in_A & !gene$RNA_reversal, gene$in_A & gene$RNA_reversal)
for (i in 1:3) {
    v <- gene[subsets[[i]]]
    x <- project(4, v$adult_change, v$adult, bounds, c(-1.2,2.6))
    checks[[paste0("D", i)]] <- check_columns(x, observed(12L + i), paste("RNA and PC1", i), tolerance = 2e-6)
}
k <- 18L
for (i in 1:7) for (g in c("ctrl","mut")) {
    k <- k + 1L
    v <- rna[gene_index == i & genotype == g][order(number)]
    x <- project(5, v$position, v$centered, c(-.56,6.56), c(-2.51,1.49))
    checks[[paste0("E",k)]] <- check_columns(x, observed(k), paste(v$gene[1],g), tolerance = 2e-6)
}
stopifnot(nrow(d) + nrow(gene) + nrow(rna) == 298L)
write_comparisons(checks, "33l.tsv")
