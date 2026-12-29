# Check the original stage after rerouting writes to a private copy.
# Keep both class-level and exact allele-independent position fields.
source("verification/contacts/compare.R")
scratch <- tempfile("paper_tables_")
dir.create(scratch)
engine <- Sys.getenv("BAP1_PYTHON","/data2/codex/work/environments/astra/bin/python")
out <- "31_panels/historical/staging"
lab <- file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"hic/cool/paper")
script <- "verification/contacts/restore_31_stages.py"
cat("Python",engine,"replaying",script,digest::digest(file=script,algo="sha256"),"\n")
stopifnot(system2(engine,c("-B",script,shQuote(scratch)))==0L)
files <- fread(file.path(scratch,"restaged.tsv"))
fwrite(files,"verification/contacts/31q2_restage.tsv",sep="\t")
checks <- list()
for (file in files$name) {
  name <- sub(".csv$","",file)
  subfolder <- if (startsWith(name,"F1")) "Figure1_domain_remodeling" else
    if (startsWith(name,"F2")) "Figure2_active_cis_loops" else "Supplementary/S1_data_quality_compartments"
  overlap <- grepl("overlap",name)
  suffix <- if (grepl("volcano|pc1_diff",name)) ".tsv.gz" else ".tsv"
  numeric_svd <- startsWith(name,"S1_pca_")
  for (period in c("dec19","later_lab")) {
    source <- if (period=="dec19") scratch else lab
    folder <- if (startsWith(name,"S1") && !overlap) "S1" else period
    y <- fread(file.path(source,subfolder,"results",file))
    if (file=="F2C_anchor_type_composition.csv") setnames(y,1L,"class")
    if (numeric_svd && file!="S1_pca_variance.csv") setnames(y,1L,"sample")
    x <- fread(file.path(out,folder,paste0(name,suffix)))
    if (!identical(names(x),names(y))) {print(names(x)); print(names(y)); stop(file)}
    id <- paste(period,name)
    if (file=="F2F_loop_fate_by_class.csv") {
      checks[[id]] <- check_columns(x,y,id,relative=1e-9,exact="n")
    } else checks[[id]] <- check_columns(x,y,id,tolerance=if (numeric_svd) 1e-9 else 1e-12,
                    exact=c("start1","end1","start2","end2","start","n_query","observed","row_i","col_j"))
  }
}
write_comparisons(checks,"31q2.tsv")
