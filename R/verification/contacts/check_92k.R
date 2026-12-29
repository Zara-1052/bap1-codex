# Rscript verification/contacts/check_92k.R
source("verification/contacts/compare.R")
d <- "92_provenance/tables/routes"
u <- "../reviews/opus_audit/upstream/results"
load_file <- function(path,name) fread(file.path(path,paste0(name,".tsv")))
checks <- list()
for (i in c("mask_genotype","mask_pairs","route_check")) {
    old <- if (i=="mask_pairs") "mask_genotype_pairs" else i
    keys <- switch(i,mask_genotype=c("public_name","reference"),mask_pairs="date",route_check=c("a","b"))
    current <- load_file(d,i)
    saved <- load_file(u,old)
    if (i=="route_check") {
        # Keep the pair identifiers distinct from the checker's two tables.
        setnames(current,keys,c("first","second"))
        setnames(saved,keys,c("first","second"))
        keys <- c("first","second")
    }
    checks[[i]] <- check_columns(current,saved,i,keys=keys,
        exact=c("n_unique_q30","n_in_lab_unreadable"),tolerance=1e-13)
}
obs <- load_file(d,"mask_genotype")
checks$range <- check_columns(obs[reference=="lab_index",.(minimum=round(min(frac_in_lab_unreadable),5),
                              maximum=round(max(frac_in_lab_unreadable),5))],
                       data.table(minimum=.00088,maximum=.00449),"lab mask range")
write_comparisons(checks,"92k.tsv")
