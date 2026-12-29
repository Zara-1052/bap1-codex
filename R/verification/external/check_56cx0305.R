# Rscript verification/external/check_56cx0305.R
source("56_cortex/cortical_effects.R")
source("verification/external/direction_checks.R")
# All original summaries were emitted without decimal formatting.
# Keep estimates tighter than the 1e-7 source direct-fit test.
# Check every site count, contrast sign and interval endpoint sign.
checks <- list()
checks$effect <- direction_file("cortical_effects",NULL,cortex_columns,1e-8,
                         signed=c("value","lo","hi","split_min","split_max"),folder=cortex_tables)
checks$split <- direction_file("cortical_splits",NULL,c(cortex_columns,"split"),1e-8,
          exact=c("sites","covered_windows_before_orientation"),signed="value",folder=cortex_tables)
checks$labels <- direction_file("cortical_contrasts",NULL,c("first","second","contrast"),1e-8,
                         signed=c("value","lo","hi"),folder=cortex_tables)
checks$mice <- direction_file("cortical_libraries",NULL,c("split","tissue","stage","library"),
                            1e-8,exact="sites",signed=c("mean_T","slope"),folder=cortex_tables)
coverage <- read_tsv(file.path(cortex_tables,"independent_support.tsv"))
key <- c("chrom","tissue","split")
reference <- read_tsv(file.path(original_direction,"cortical_design.tsv.gz"))
matched <- subset(reference,group=="gain" & rule=="paired1" & split %in% c(11,22))
matched$windows <- matched$covered_windows
checks$coverage <- compare_tables(coverage,matched[names(coverage)],"library support",key)
save_comparison(do.call(rbind,checks),"verification/external/56cx0305.tsv")
