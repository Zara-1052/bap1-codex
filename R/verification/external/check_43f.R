# Rscript verification/external/check_43f.R
# Reselect the plotted values using the source figure criteria. The split
# means use 2e-10 absolute. Match estimates use the solver criterion in 43de.
source("verification/external/estimates.R")
ref <- "../investigations/specificity/results"
plotted <- function(key) read_tsv(file.path("43_specificity/tables",paste0("figure_",key,".tsv")))
s <- subset(read_tsv(file.path(ref,"split_effects.tsv")),reference=="lineage" & width==401 & min_signal==10)
a <- subset(s,outcome=="spatial_h")
b <- subset(s,outcome %in% c("core_h","flank_h"))
c_data <- rbind(data.frame(a[c("train","decile","n")],age="P12",change=a$early),
                data.frame(a[c("train","decile","n")],age="adult",change=a$delta))
d <- subset(read_tsv(file.path(ref,"overlap_effects.tsv")),reference=="small" & train_batch==0 & outcome=="spatial_h")
fields <- c("training","holdout","frac_lower","frac_higher","mean_ctrl","mean_mut","delta","lo","hi","early")
ev <- rbind(compare_estimates(plotted("spatial")[names(a)],a,"A",c("train","decile"),fields,2e-10,2e-12),
            compare_estimates(plotted("position")[names(b)],b,"B",c("train","decile","outcome"),fields,2e-10,2e-12),
            compare_tables(plotted("ages_table")[names(c_data)],c_data,"C",c("train","decile","age"),"change",2e-10),
            compare_estimates(plotted("matched")[names(d)],d,"D",c("case","model"),
                              setdiff(names(d),c("pairs","train_batch","case","reference","model","outcome")),2e-9,2e-11))
save_comparison(ev,"verification/external/43f.tsv")
