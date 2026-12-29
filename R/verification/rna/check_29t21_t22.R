# Rscript verification/rna/check_29t21_t22.R
# Check the plotted rows against the original studies. Independently
# reproduce the reported three-place rounding from the exact originals.
source("verification/rna/takei_checks.R")
figures <- "29_takei/figures"
pair <- fread(file.path(panel_source,"takei_paircheck_effects.tsv"))[scale=="ratio" & source=="assigned"]
median <- fread(file.path(panel_source,"takei_median_models.tsv.gz"))
depth <- fread(file.path(panel_source,"takei_depth_summary.tsv"))
inputs <- list(assigned_responses=pair[rule!="two_minus_one"],assignment_differences=pair[rule=="two_minus_one"],
    regional_increment=median[target=="me3_d" & first=="Granule_all" & second=="baseline" &
                                     population %in% c("regional","single")],
    matched_advantage=depth[adjust=="context" & target %in% c("k36me2_d","me3_d")])
markers <- c(intensity="H3K27me2 median",frequency="H3K27me2 fraction",
             without_K27me3="H3K27me2-only fraction",both_marks="Dual-positive fraction",
             cell_weighted="H3K27me2 only, equal cells")
models <- c(minimal="Sequence and coverage",context="+ Laboratory controls",
            normal="+ Developmental ChIP",joint="+ Other genotype responses")
assays <- c(k36me2_d="Adult H3K36me2",me3_d="Adult H3K27me3")
checks <- list()
for (label in names(inputs)) {
  data <- fread(file.path(figures,paste0(label,".tsv")))
  old <- inputs[[label]]
  stopifnot(nrow(data)==nrow(old))
  if (label %in% c("assigned_responses","assignment_differences"))
    stopifnot(all(data$marker==markers[old$selection]))
  if (label=="assigned_responses")
    stopifnot(all(data$cohort==c(one="Mouse 1",two="Mouse 2",average="Averaged weights")[old$rule]))
  if (label=="regional_increment")
    stopifnot(all(data$model==models[old$adjust]),
              all(data$population_label==c(regional="200 kb region",single="Single 4,001 bp site")[old$population]))
  if (label=="matched_advantage")
    stopifnot(all(data$panel==paste(assays[old$target],"vs",old$other)))
  checks[[label]] <- compare_sheet(as.data.frame(data[,names(old),with=FALSE]),as.data.frame(old),label,
                        atol=1e-9,rtol=1e-10,signed=c("delta","adult","low","high","balanced","full"))
}
write_checks(do.call(rbind,unname(checks)),"verification/rna/29t21.tsv")
reference <- median[target=="me3_d" & first=="Granule_all" & second=="baseline"]
complete <- c(reference[adjust=="minimal" & population=="regional",q2],
        reference[adjust=="normal" & population=="regional",low],
        reference[adjust=="joint" & population=="single",high],
        depth[adjust=="context" & target=="k36me2_d" & other=="Purkinje",low])
reported <- fread(file.path(transfer,"report_corrections.tsv"),colClasses=list(character=c("written","corrected")))
claims <- fread("verification/rna/29t_written.tsv",colClasses=list(character="written"))[agrees==FALSE]
stopifnot(identical(claims$written,reported$written),max(abs(complete-reported$full_precision))<1e-10,
          identical(sprintf("%.3f",complete),reported$corrected))
print(reported)
