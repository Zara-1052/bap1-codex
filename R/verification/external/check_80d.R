# Rscript verification/external/check_80d.R
# Require every count, band and single-precision signal value to
# agree exactly with the per-preparation arrays. The input HDF5
# encoding can differ when chapter 02 has been run locally.
source("verification/core/compare.R")
source("80_discordance/chromatin_profiles.R")
source("shared/precision.R")
source("shared/geo_records.R")
root <- Sys.getenv("BAP1_DISCORD_MARKS","80_discordance/marks")
reference <- Sys.getenv("BAP1_DISCORD_REF")
if(!nzchar(reference)) stop("Run verification/external/recover_80d.py with a new BAP1_DISCORD_REF")
test <- nzchar(Sys.getenv("BAP1_DISCORD_LIBRARIES"))
file <- file.path(if (test || root!="80_discordance/marks") root else discord_tables,"marks_qc.tsv")
data <- read_tsv(file)
metadata <- read_tsv(file.path(discord_tables,"marks.tsv"))
old <- read_tsv("../investigations/discordance/results/marks_qc.tsv")
stopifnot(!anyDuplicated(data$name))
if (!test) stopifnot(identical(data$name,old$name))
fields <- c("name","readable","unique","n")
raw <- metadata$name[metadata$kind=="count"]
checks <- compare_tables(data[fields],old[match(data$name,old$name),fields],"library counts")
stopifnot(all(data$source_sha256[data$name %in% raw]==old$source_sha256[match(data$name[data$name %in% raw],old$name)]))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
check_one <- function(i) {
  name <- data$name[i]
  given <- old[old$name==name, ]
  y <- file.path(reference,"marks",paste0(name,".npz"))
  stopifnot(file_sha(y)==given$sha256,file_sha(file.path(root,paste0(name,".rds")))==data$sha256[i])
  orig <- read_npz(y,c("zones","values","grid"))
  z <- load_band_counts(name,root)
  stopifnot(identical(colnames(z$values),as.character(orig$zones)),identical(dim(z$values),dim(orig$values)))
  g <- unlist(z$grid,use.names=FALSE)
  stopifnot(length(g)==length(orig$grid))
  bad <- colSums(z$values!=orig$values)
  gap <- abs(z$values-orig$values)
  data.frame(name,zone=colnames(z$values),n=nrow(z$values),failed=bad,
    maximum=apply(gap,2,max),first=vapply(1:ncol(gap),function(j) which(gap[,j]>0)[1]-1L,0L),
    grid_sites=length(g),grid_failed=sum(g!=orig$grid),source_bytes_equal=data$source_sha256[i]==given$source_sha256)
}
parts <- parallel::mclapply(seq_len(nrow(data)),check_one,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(data$name[bad[1]]," ",parts[[bad[1]]])
audit <- do.call(rbind,parts)
tag <- if (test) "80d_examples" else if (root=="80_discordance/marks") "80d" else "80d_rebuilt"
write_precise(audit,paste0("verification/external/",tag,"_values.tsv"))
print(head(audit[audit$failed>0L | audit$grid_failed>0L, ]))
cat(sum(audit$n),"profile values,",sum(audit$grid_sites)/10,"grid counts\n")
save_comparison(checks,paste0("verification/external/",tag,".tsv"))
stopifnot(all(audit$failed==0L),all(audit$grid_failed==0L))
