# Rscript verification/contacts/check_35e1.R
# Every key must agree across the two independent enumerations.
source("verification/contacts/axis_comparison.R")
source("35_partners/partner_choice.R")
out <- "35_partners/tables"
checks <- list()
for (ch in chromosomes) {
    d <- readRDS(choice_path("P13_ice_ctrl",ch))
    first <- d$links[d$keep$twofold, .(center,distance,preferred = ifelse(prefer_right,right,left),
                                         other = ifelse(prefer_right,left,right))]
    second <- readRDS(file.path(out,"independent",paste0(ch,".rds")))
    checks[[ch]] <- check_columns(first,second,ch,c("center","distance"))
}
raw <- fread(file.path(axis_prior,"choice_chrom_P13_ice_ctrl.tsv.gz"))[subset == "twofold" & outcome == "fraction"]
actual <- fread(file.path(out,"independent_counts.tsv"))
checks$counts <- check_columns(actual,raw,"twofold counts","chrom",fields = names(actual))
write_comparisons(checks,"35e1.tsv")
