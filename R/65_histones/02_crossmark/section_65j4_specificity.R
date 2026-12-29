# 65_histones/02_crossmark/section_65j4_specificity.R
# Does the opposing mark rise more at peaks than in their neighbourhood?
# Unit    One 4H or 4C peak in an adult histone panel.
# Inputs  65j ordered counts, total fragment and 100 bp midpoint denominators.
# Outputs 65_histones/02_crossmark/tables/models/<coordinate>_<quality>/
#         <analysis>/specificity_{filtered,unfiltered}.{rds,tsv}
# From research/R in R_env run
# Rscript 65_histones/02_crossmark/section_65j4_specificity.R

source("65_histones/02_crossmark/mark_models.R")
folder <- "65_histones/02_crossmark/tables/models"
coordinates <- c("lab","bed")
chosen <- Sys.getenv("HISTONE_EDGE","all")
if (chosen!="all") coordinates <- match.arg(chosen,coordinates)
panels <- c("4H"="K27ac_inK27me3","4C"="K27me3_inK27ac")

# 1. A local flank can rise with a peak. Measuring against the flank
# asks a different question than scaling by depth or remote fragments.
# Each size factor is centered by the geometric mean in this analysis.
reference_models <- function(x,filter) {
  list(depth_g=wald_result(x,"full",~genotype,TRUE,filter),
       depth_dg=wald_result(x,"full",~date+genotype,TRUE,filter),
       closure_g=wald_result(x,"closure",~genotype,TRUE,filter),
       closure_dg=wald_result(x,"closure",~date+genotype,TRUE,filter),
       flank_g=wald_result(x,"flank",~genotype,TRUE,filter),
       flank_dg=wald_result(x,"flank",~date+genotype,TRUE,filter),
       remote_g=wald_result(x,"remote",~genotype,TRUE,filter),
       remote_dg=wald_result(x,"remote",~date+genotype,TRUE,filter))
}

# 2. Keep the significance contrast separate from the ratio of
# normalized group means. The latter uses a half-count pseudocount.
# Count opposite signs among calls shared by lab and refit. Also
# show the broader comparison among all significant lab rows.
specificity <- function(x,fit,panel,name) {
  result <- calls(fit)
  lab <- x$lab
  significant <- lab$FDR<=.05
  positive <- significant & lab$Fold>0
  negative <- significant & lab$Fold<0
  changed <- sign(result$logFC)!=sign(lab$Fold)
  keys <- strsplit(name,"_",fixed=TRUE)[[1]]
  data.frame(coordinate=x$coordinate,panel,mapq=x$quality,reference=keys[1],design=keys[2],
    n=nrow(x$y),up=sum(result$up),down=sum(result$down),
    median_log2_ratio=median(fit$ratio),frac_pos=mean(fit$ratio>0),
    lab_up=sum(positive),lab_down=sum(negative),overlap_up=sum(positive & result$up),
    overlap_down=sum(negative & result$down),opposite_calls=sum(significant & changed & result$FDR<.05),
    opposite_all_lab=sum(significant & changed),ratio_pearson=cor(fit$ratio,lab$dConc))
}

# 3. The first calculation suppressed independent filtering. Its
# successor kept low-expression filtering, as in DiffBind. Save both.
active <- strsplit(Sys.getenv("HISTONE_PANELS","4H_q15,4H_q0,4C_q15,4C_q0"),",")[[1]]
filters <- switch(Sys.getenv("HISTONE_FILTER","all"),
  both=c(FALSE,TRUE),filtered=TRUE,unfiltered=FALSE,all=c(FALSE,TRUE))
stopifnot(length(filters)>0L,all(active %in% c("4H_q15","4H_q0","4C_q15","4C_q0")))
run_panel <- function(panel,coord,quality) {
  if (!paste(panel,quality,sep="_") %in% active) return(invisible(NULL))
  path <- file.path(folder,paste(coord,quality,sep="_"),panels[[panel]])
  x <- readRDS(file.path(path,"input.rds"))
  stopifnot(identical(sort(x$samples$sample),x$samples$sample))
  for (filter in filters) {
    fits <- reference_models(x,filter)
    report <- do.call(rbind,lapply(names(fits),function(arm) specificity(x,fits[[arm]],panel,arm)))
    label <- if (filter) "specificity_filtered" else "specificity_unfiltered"
    print(report[c("panel","mapq","reference","design","up","down","median_log2_ratio","overlap_up")])
    saveRDS(fits,file.path(path,paste0(label,".rds")))
    write_precise(report,file.path(path,paste0(label,".tsv")))
    cat(format(Sys.time()),"saved",label,"in",path,"\n")
  }
}
for (coord in coordinates) {
  run_panel("4H",coord,"q15")
  run_panel("4H",coord,"q0")
  run_panel("4C",coord,"q15")
  run_panel("4C",coord,"q0")
}
print(sessionInfo())
