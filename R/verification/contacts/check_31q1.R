# Compare every original display cell to the R restage in its
# actual export order. The CSV contains the pre-rounded null output
# and a second decimal parser. Allow its existing 1e-12 tolerance.
source("verification/contacts/compare.R")
prior <- "../paper/sources"
release <- "../reviews/synthesis_contacts/data/lab"
out <- "31_panels/historical/staging"
lab <- file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"hic/cool/paper")
folders <- c("Figure1_domain_remodeling","Figure2_active_cis_loops","Supplementary/S1_data_quality_compartments")
panels <- c("F1C_overlap_enrichment","F2E_overlap_enrichment","S1_overlap_cmpt_P13")
files <- paste0(panels,".csv")
pinned <- file.path(release,c("F1C.csv","F2E.csv","S1F.csv"))
stages <- list(dec19=file.path(prior,files),dec20_spatial=pinned,
       dec20_shuffle=c(pinned[1],"../synthesis/hic/F2E.csv",pinned[3]),
       later_lab=file.path(lab,folders,"results",files))
checks <- list()
for (version in names(stages)) for (i in seq_along(files)) {
  x <- fread(file.path(out,version,paste0(panels[i],".tsv")))
  y <- fread(stages[[version]][i])
  stopifnot(identical(names(x),names(y)))
  id <- paste(version,panels[i])
  checks[[id]] <- check_columns(x,y,id,exact=c("row_i","col_j","n_query","observed"),
                                tolerance=1e-12,relative=1e-13)
}
figures <- fread(file.path(out,"overlap_versions.tsv"))
for (panel_id in c("1C","2E","S1F")) {
  old <- figures[panel==panel_id & version=="dec20_shuffle"]
  new <- figures[panel==panel_id & version=="full_bed"]
  stopifnot(identical(old$query,new$query),identical(old$target,new$target))
  print(data.table(panel=panel_id,sign=sum(sign(old$log2OR)!=sign(new$log2OR)),calls=sum(old$sig!=new$sig)))
}
write_comparisons(checks,"31q1.tsv")
