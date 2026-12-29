# Rscript verification/external/check_41k.R
# Independently select plotted data using the source figure's selectors.
# The archived panel D subtracts two ten-digit values (absolute 1e-8 bound).
source("verification/external/estimates.R")
original <- function(suffix) read_tsv(file.path("../investigations/development/results",
                                                   paste0("frank_",suffix,".tsv.gz")))
plot_data <- function(key) read_tsv(file.path("41_development/tables",paste0("figure_",key,".tsv")))
a <- subset(original("tracks"),subset=="AC" & window=="near" & method=="log2_ratio" & grepl("_ac_",track))
b <- subset(original("contrasts"),subset %in% c("AC","AC_bothDHS","AC_noZic","AC_noCTCF") &
              method == "log2_ratio" & mark == "ac" & window=="near")
c <- subset(original("CG"),subset=="AC" & stage=="adult" & mark=="hmc" & class %in% c("early","late") &
              region %in% c("core_matched","flank_matched"))
d <- subset(original("CG_libraries"),subset=="AC" & region=="core_minus_flank" & mark=="hmc")
d <- merge(subset(d,class=="early",c(sample,value)),subset(d,class=="late",c(sample,value)),by="sample")
d <- data.frame(sample=d$sample, value=d$value.y - d$value.x)
ev <- rbind(
  compare_tables(plot_data("ratios")[names(a)],a,"A","track",c("early_signal","late_signal","value"),2e-10,5.1e-10),
  compare_estimates(plot_data("effects")[names(b)],b,"B",c("subset","stage"),effect_fields,2e-10,5.1e-10),
  compare_estimates(plot_data("adult")[names(c)],c,"C",c("region","class"),effect_fields,2e-10,5.1e-10),
  compare_tables(plot_data("profile")[names(d)],d,"D","sample","value",1e-8))
save_comparison(ev,"verification/external/41k.tsv")
