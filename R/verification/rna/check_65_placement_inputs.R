# Rscript verification/rna/check_65_placement_inputs.R (mariner_env).
source("verification/rna/histone_checks.R")
source("31_panels/panel_intervals.R")
folder <- "65_histones/05_placement/tables"
lab_runs <- "/data2/rs_256/workdir/overlap/runs"
case <- c(H2AZ="260818_H2Az_crosswise",S1G_candidate="261023_H2Aub_fullpeak_rerun")
checks <- list()
for (study in names(case)) {
  root <- file.path(lab_runs,case[[study]])
  d <- readRDS(file.path(folder,paste0(study,".rds")))
  for (mode in names(d$staged)) {
    for (key in names(d$staged[[mode]])) {
      file <- if (mode=="universe") file.path(root,"universes",paste0("U_",key,".bed")) else
        file.path(root,"beds",if (study=="H2AZ") mode else "",paste0(key,".bed"))
      ref <- read_autosomes(file)[order(chrom,start,end)]
      x <- d$staged[[mode]][[key]][, ..bed_key]
      label <- paste(study,mode,key)
      checks[[label]] <- compare_sheet(x,ref,label)
      if (mode!="universe") {
        result <- if (study=="H2AZ") file.path(root,paste0(mode,"_spatial")) else file.path(root,"spatial")
        csv <- list.files(result,pattern="combined[.]csv$",full.names=TRUE)
        expected <- fread(csv)
        count <- unique(expected[QuerySet==key,n_query])
        stopifnot(length(count)==1L,count==nrow(d$masked[[mode]][[key]]))
      }
    }
  }
}
write_checks(do.call(rbind,checks),file.path("verification/rna",paste0("65_placement_inputs",Sys.getenv("CHECK_SUFFIX",""),".tsv")))
