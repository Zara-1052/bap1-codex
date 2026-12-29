# From research/R on EC2 run   Rscript verification/rna/check_18_inputs.R
# File content and byte length take precedence over mutable modification times.
ref <- "../investigations/local_rna/results"
files <- read.delim(file.path(ref,"input_manifest.tsv"))
tiles <- read.delim(file.path(ref,"tile_array_manifest.tsv"))
bam <- jsonlite::read_json(file.path(ref,"bam_inputs.json"))
grid <- jsonlite::read_json(file.path(ref,"tile_inputs.json"))
products <- lapply(bam,function(item) {
  data.frame(path = file.path("/data2/codex/work/retained/local_rna",names(item$output_hashes)),
             sha256 = unlist(item$output_hashes,use.names = FALSE),bytes = NA_real_)
})
included <- data.frame(path = file.path(ref,"tile_arrays",tiles$file),bytes = tiles$bytes,sha256 = tiles$sha256)
source <- data.frame(path = tiles$source,bytes = tiles$bytes,sha256 = tiles$sha256)
extra <- data.frame(path = c(grid$site_set,"/data2/codex/work/retained/local_rna/tile_counts",
                            "../investigations/local_rna/tile_counts.cpp","../investigations/local_rna/extract.py",
                            file.path(ref,"sites.tsv")),
                    sha256 = c(grid$site_set_sha,grid$program,grid$source,bam[[1]]$program_sha,bam[[1]]$site_set_sha),bytes = NA_real_)
stopifnot(all(vapply(bam,function(i) i$program_sha == bam[[1]]$program_sha &&
                       i$site_set_sha == bam[[1]]$site_set_sha,logical(1))))
all <- rbind(files[c("path","bytes","sha256")],included,source,do.call(rbind,products),extra)
all$bytes_observed <- file.size(all$path)
all$sha256_observed <- vapply(all$path,function(p) digest::digest(file = p,algo = "sha256"),character(1))
all$pass <- all$sha256 == all$sha256_observed & (is.na(all$bytes) | all$bytes == all$bytes_observed)
write.table(all,"verification/rna/18_inputs.tsv",quote = FALSE,row.names = FALSE,sep = "\t")
if (!all(all$pass)) {print(all[!all$pass, ]);stop("Inspect original input versions")}
cat(nrow(all),"input file identities agree\n")
