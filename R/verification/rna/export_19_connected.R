# From research/R in mariner_env, with a fresh private TMPDIR, run
# Rscript verification/rna/export_19_connected.R
# Serialize the new R count sums for an isolated reference implementation.
source("shared/formats.R")
inputs <- "19_long_genes/tables"
dest <- file.path(Sys.getenv("TMPDIR"),"contact_replay")
if (!dir.create(dest,showWarnings = FALSE)) stop("Use a new directory for the replay")
pa <- reticulate::import("pyarrow",convert = FALSE)
pq <- reticulate::import("pyarrow.parquet",convert = FALSE)
records <- list()
for (tag in c("lab100","lab25","public_unmasked")) {
  file <- file.path(inputs,paste0(tag,"_contacts.rds"))
  x <- readRDS(file)
  output <- file.path(dest,paste0(tag,".parquet"))
  pq$write_table(pa$Table$from_pandas(reticulate::r_to_py(x),preserve_index = FALSE),output,compression = "zstd")
  records[[tag]] <- data.frame(tag,file,source_sha = digest::digest(file = file,algo = "sha256"),
                   transfer_sha = digest::digest(file = output,algo = "sha256"),rows = nrow(x))
  cat(tag,nrow(x),"R contact sums\n")
}
readr::write_tsv(do.call(rbind,records),"verification/rna/19_connected_inputs.tsv",num_threads = 1)
