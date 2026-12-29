# Rscript verification/external/check_47st.R
# Require all assignment and event decisions, plotted groups and axes.
# Regression computed by QR in R, by SVD in the original. Compare
# unrounded direct effects to 1e-11 and the ten-digit table to one
# displayed place. Test direct vs source data separately from 47t's
# wider direct-vs-float32 check, where storage precision changes.
source("verification/core/compare.R")
source("shared/precision.R")
tables <- "47_progression/tables"
direct <- "47_progression/direct"
ref <- "../investigations/progression/results"
checks <- list()
for (tag in c("quintile_effects","quintile_libraries","adult_quintile_pairs","quintiles","cpg_check")) {
  review <- tag %in% c("quintiles","cpg_check")
  file <- paste0(tag,".tsv")
  x <- read_tsv(file.path(if (review) direct else tables,file))
  y <- read_tsv(file.path(if (review) "../reviews/stage" else ref,file))
  fields <- switch(tag,quintile_effects=c("delta","se","lo","hi","ctrl","mut","paired_min","paired_max"),
                    quintile_libraries="percent",adult_quintile_pairs="contrast",
                    quintiles=c("minimum","maximum"),cpg_check=c("direct","stored"))
  checks[[tag]] <- compare_tables(x,y,tag,numeric_fields=fields,atol=1e-11,rtol=if (review) 0 else 1e-9)
}
panels <- readRDS(file.path(tables,"activity_plot.rds"))
counts_by_group <- subset(read_tsv(file.path(ref,"switch_quintiles.tsv.gz")),marker=="d14" & population=="P12_both")
counts <- cbind(retained=counts_by_group$persist,other=counts_by_group$n-counts_by_group$persist-counts_by_group$switch,reversed=counts_by_group$switch)
stopifnot(identical(as.numeric(panels$a$genes),as.numeric(t(counts))),
          all(abs((panels$a$top-panels$a$base)-panels$a$genes/panels$a$n)<1e-14),
          all(panels$a$position>= -.08 & panels$a$position<=1.08),
          all(panels$b$lo>= -2.05 & panels$b$hi<=1.9),all(panels$c$contrast>= -3 & panels$c$contrast<=3.4),
          all(panels$d$lo>= -2.9 & panels$d$hi<=3.25))
tests <- subset(read_tsv(file.path(ref,"second_study_effects.tsv")),population=="early_calls" &
                 age=="adult" & side=="difference" & metric %in% c("mc","hmc") &
                 reference %in% c("P20","P20inner","P21ratio","P7ratio","P21input"))
checks$d <- compare_tables(panels$d[names(tests)],tests,"panel_d",keys=c("metric","reference"),
                           numeric_fields=c("delta","se","lo","hi","ctrl","mut","paired_min","paired_max"),atol=1e-11)
fifths <- subset(read_tsv(file.path(ref,"switch_quintile_ids.tsv.gz")),population=="P12_both")
ordered <- read_tsv(file.path(direct,"ranking.tsv"))
checks$assignments <- compare_tables(ordered[c("id","group")],fifths[c("id","group")],"rankings",keys="id")
save_comparison(do.call(rbind,checks),"verification/external/47st.tsv")
