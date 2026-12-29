# From research/R   Rscript verification/rna/check_62written.R
# Independent printed statements in reviews/integrated/assessment.md.
source("verification/rna/mixture_tables.R")
source("verification/rna/printed_claims.R")
adult <- read62("observed_pairs.tsv")
assignment <- read62("rescreen_assignments.tsv")
rescreen <- read62("rescreen.tsv")
contrast <- read62("sampling.tsv")
mass <- subset(read62("matched_reference_levels.tsv"),early_refs)
matched <- subset(read62("matched_reference.tsv"),early_refs & mature==7)
span <- read62("coverage_sensitivity_summary.tsv")
keys <- c("F1","F2","M1","M2")
fields <- c(keys,"value","lo","hi")
show <- list()
lines <- c(calibrated_KR="-9.31 -8.57 -9.13 -8.02 -8.76 -9.68 -7.83",
           calibrated_Ac="4.60 4.69 3.60 4.96 4.46 3.51 5.41",
           calibrated_KR_minus_Ac="-13.91 -13.26 -12.73 -12.98 -13.22 -14.03 -12.41",
           chromatin_KR_minus_Ac="-5.43 -4.69 -4.24 -4.58 -4.73 -5.53 -3.93",
           local_ub_KR_minus_Ac="-15.83 -14.30 -14.61 -14.85 -14.90 -15.95 -13.85",
           evoc_slope_T="-1.425 -1.545 -1.478 -1.575 -1.506 -1.613 -1.399",
           em_slope_T="-1.430 -1.506 -1.524 -1.475 -1.484 -1.549 -1.418")
for (key in names(lines))
  show[[key]] <- printed_claim(key,unlist(adult[adult$term==key,fields]),lines[key])
drop <- adult[match(c("calibrated_KR_minus_Ac","evoc_slope_T","em_slope_T"),adult$term),]
show$drop <- printed_claim("remove pair from final estimate",as.vector(t(drop[c("min_drop","max_drop")])),
                           "-13.39 -12.99 -1.533 -1.483 -1.502 -1.470")
s <- c("KR_T","Ac_T","diff_T","diff_C_T","coef_1_T","coef_1_EM")
for (key in c("none","B1","B2")) {
  written <- switch(key,none="-9.59 5.43 -15.02 -0.06 -1.604 -1.501",
                    B1="-9.12 6.09 -15.21 -0.32 -1.719 -1.482",
                    B2="-9.96 5.57 -15.53 0.01 -1.711 -1.613")
  show[[key]] <- printed_claim(key,unlist(rescreen[rescreen$exclude==key,s]),written)
}
omitted <- rescreen[rescreen$exclude %in% keys,s]
show$range <- printed_claim("remove pair throughout",unlist(lapply(omitted,range)),
  "-9.85 -9.44 5.37 5.59 -15.22 -14.92 -0.09 0.00 -1.686 -1.545 -1.588 -1.452")
show$imbalance <- printed_claim("control 5hmCG range",rev(range(rescreen$diff_C_H)),"-1.23 -1.92")
show$screen <- printed_claim("window, site and assignment counts",
  c(nrow(read62("rescreen_grid.rds")),range(assignment$n1),nrow(assignment)),"1478795 3052 3429 40",TRUE)
show$chemistry <- printed_claim("small sample T M H",unlist(rescreen[rescreen$exclude=="none",
                                          c("coef_1_T","coef_1_M","coef_1_H")]),"-1.604 -0.778 -0.823")
for (key in c("uniform","target","disjoint_difference")) {
  d <- contrast[contrast$sample==key & contrast$term=="M_minus_H",]
  written <- switch(key,uniform="0.044 -0.789 0.878",target="-0.497 -0.646 -0.348",
                    disjoint_difference="0.574 -0.282 1.429")
  show[[key]] <- printed_claim(key,unlist(d[c("value","lo","hi")]),written)
}
parts <- subset(contrast,startsWith(sample,"partition") & term=="M_minus_H")
show$partitions <- printed_claim("H versus M",c(nrow(parts),sum(parts$value>=0)),"30 3",TRUE)
methods <- list(calibrated=c("2758 5710","13.20 9.93 3.28 0.68 5.59"),
                normal=c("2709 5619","11.13 10.82 0.32 -2.41 2.57"),
                full=c("2709 5619","4.35 8.53 -4.18 -9.09 -1.16"),
                rise=c("619 1108","15.03 7.27 7.76 2.37 9.99"))
for (model in names(methods)) {
  levels <- mass[mass$mature==7 & mass$model==model,]
  k <- which(matched$model==model & matched$term=="excess")
  y <- matched[matched$model==model,]
  show[[paste(model,"counts")]] <- printed_claim(paste(model,"counts"),
    c(min(levels$windows[levels$arm=="KR"]),min(levels$windows[levels$arm=="Ac"])),methods[[model]][1],TRUE)
  show[[paste(model,"bound")]] <- printed_claim(paste(model,"bound"),
    c(y$mean[match(c("Ac_minus_KR","range"),y$term)],unlist(matched[k,c("mean","lo","hi")])),
    methods[[model]][2])
}
x <- subset(mass,mature==12 & model=="calibrated")
show$sparse <- printed_claim("twelve mature classes and early",
    c(range(x$windows[x$arm=="KR"]),range(x$windows[x$arm=="Ac"])),"341 364 605 638",TRUE)
show$sparse_means <- printed_claim("twelve-class coverage, ten-profile range",
    unlist(span[span$mature==12 & span$profiles==10 & span$model=="calibrated",c("observed","span")]),
    "11.87 13.78")
show$weight <- printed_claim("lowest percentage weight to nearest percentage point",
                                min(100*mass$mass[mass$mature==7]),"94")
save_claims(show,"verification/rna/62written.tsv")
