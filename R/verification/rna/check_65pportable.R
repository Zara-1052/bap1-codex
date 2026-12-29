# From research/R in mariner_env   Rscript verification/rna/check_65pportable.R
# Portability proof only. Stage just the listed inputs and sources under
# the translation scratch root. Point all lab and Python paths at absent
# locations. No reference tables are staged as outputs for comparison.
source("shared/precision.R")
folder <- "65_methylation_panels"
project <- getwd()
proof <- file.path(project,"verification/rna")
scratch <- Sys.getenv("TMPDIR")
stopifnot(dir.exists(scratch))
copy <- tempfile("result5_minimal_",tmpdir=scratch)
stopifnot(dir.create(copy))
data <- c("65_methylation_context/tables/annotated.rds","66_noncg/tables/legacy86/gene_ub.tsv.gz",
   "66_noncg/tables/legacy86/gene_marks.rds","70_purkinje/tables/neuronal_mappings.tsv.gz",
   file.path(folder,"tables",c("cg_coordination_unique_symbols.tsv.gz","cg_coordination_interval_calls.tsv.gz",
     "mecp2_gene_level_all_assigned.tsv.gz","knownGene_starts.rds","dmr_states.rds","gst_states.rds",
     "gene_bootstrap.rds","pool_contrasts.tsv","heatmap.rds","heatmap_profiles.tsv",
     "heatmap_state_composition.tsv","heatmap_direction.tsv","control_measures.rds")))
ids <- c("03","04b","08","08b","08c","10","11b","12","13","16b","17","17b","17c","18","19")
files <- setNames(vapply(ids,function(k) {
  f <- Sys.glob(file.path(folder,paste0("section_65p",k,"_*.R")))
  stopifnot(length(f)==1)
  f
},""),ids)
helpers <- c(file.path("shared",c("formats.R","intervals.R","measurements.R","precision.R")),
  "65_methylation_context/context_inputs.R",
  file.path(folder,c("panel_inputs.R","chromatin_context.R","autosome_resampling.R","state_tables.R",
         "polycomb_odds.R","heatmap_colors.R")))
inputs <- c(data,files,helpers)
stopifnot(!anyDuplicated(inputs),all(file.exists(inputs)))
# An allow-list against accidental loading of absolute lab paths.
for (path in c(files,helpers)) {
  lines <- readLines(path,warn=FALSE)
  unexpected <- grep("/data2/|/home/|\\.\\./(investigations|reviews)/",lines,value=TRUE)
  if (length(unexpected)) print(unexpected)
  if (length(unexpected) && !path %in% helpers) stop(path)
}
for (path in inputs) {
  target <- file.path(copy,path)
  dir.create(dirname(target),recursive=TRUE,showWarnings=FALSE)
  stopifnot(file.copy(path,target,overwrite=FALSE))
}
manifest <- data.frame(file=unname(inputs),kind=ifelse(inputs %in% data,"measurement","source"),
                       bytes=file.size(inputs),sha256=vapply(inputs,function(p) digest::digest(file=p,algo="sha256"),""))
write_precise(manifest,file.path(proof,"65p_portable_inputs.tsv"))
cat("Measurement inputs",length(data),"bytes",sum(file.size(data)),"\n")
Sys.setenv(BAP1_REPOS=file.path(copy,"absentLab"),BAP1_BINS=file.path(copy,"absentBins"),
    BAP1_WORK=file.path(copy,"absentWork"),RETICULATE_PYTHON=file.path(copy,"absentPython"),
    TABIX=file.path(copy,"absentTabix"),METH4_TABLES="65_methylation_context/tables",
    METH5_GST="66_noncg/tables",METH5_TABLES="65_methylation_panels/tables",
    METH5_FIGURES="65_methylation_panels/figures")
setwd(copy)
for (k in ids) {
  binary <- if (k %in% c("11b","17c","18")) "/home/ubuntu/miniconda3/envs/cleave/bin/Rscript" else
    file.path(R.home("bin"),"Rscript")
  cat("Isolated run",binary,files[k],"\n")
  stopifnot(system2(binary,shQuote(files[k]))==0L)
}
products <- setdiff(list.files(folder,recursive=TRUE,full.names=TRUE),inputs)
setwd(project)
stopifnot(length(products)>50,all(file.exists(products)))
# Verify data and every rendered page against the separate full-project run.
existing <- read.delim(file.path(proof,"65p_connected.tsv"),check.names=FALSE)
check <- do.call(rbind,lapply(products,function(path) {
  name <- sub(paste0("^",folder,"/"),"",path)
  target <- file.path(copy,path)
  lookup <- existing[existing$file==name,]
  stopifnot(nrow(lookup)>0L)
  if (endsWith(path,".pdf")) {
    count <- grep("^Pages:",system2("pdfinfo",shQuote(target),stdout=TRUE),value=TRUE)
    stopifnot(nrow(lookup)==as.integer(sub("^Pages: *","",count)))
  }
  lookup$isolated <- vapply(lookup$page,function(page) {
    if (!page) return(digest::digest(file=target,algo="sha256"))
    command <- sprintf("set -o pipefail; pdftoppm -r 144 -f %d -l %d -singlefile -png %s | sha256sum",
                       page,page,shQuote(target))
    result <- system2("bash",c("-c",shQuote(command)),stdout=TRUE)
    stopifnot(is.null(attr(result,"status")),length(result)==1L)
    substr(result,1,64)
  },"")
  lookup$agree <- lookup$isolated==lookup$original
  lookup[c("file","page","original","isolated","agree")]
}))
write_precise(check,file.path(proof,"65p_portable.tsv"))
print(table(check$page>0,check$agree))
print(subset(check,!agree))
stopifnot(all(check$agree))
cat("Verified",length(products),"isolated products in",length(ids),"sections\n")
