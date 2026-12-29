# 81_joint_sites/section_81e_individual_signals.R
# Can we compare all chromatin libraries on the identical set of DNA intervals?
# Unit: one library signal or raw midpoint count in a selected spatial band.
# Inputs: 80c–d verified library measurements and 81d fixed interval rows.
# Outputs: 81_joint_sites/selected/chromatin_<zone>.rds and tables/band_libraries.tsv
# Working directory: research/R
# Rscript 81_joint_sites/section_81e_individual_signals.R

source("81_joint_sites/selected_panel.R")
source("80_discordance/chromatin_profiles.R")
source("shared/geo_records.R")
meta <- read.delim(file.path(discord_tables,"marks.tsv"))
qc <- read.delim(file.path(discord_tables,"marks_qc.tsv"))
panel <- read_panel_map()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
stopifnot(identical(meta$name,qc$name),!anyDuplicated(meta$name))
meta$lib <- qc$readable
meta$arm <- paste(meta$stage,meta$mark,sep="_")

# 1. Counts and 50 bp track averages have different units. Preserve
# those units here. A later comparison converts only counts to CPM.
read_library <- function(i) {
  id <- meta$name[i]
  path <- file.path("80_discordance/marks",paste0(id,".rds"))
  if (file_sha(path)!=qc$sha256[i]) stop("Library profile changed for ",id)
  data <- load_band_counts(id)
  stopifnot(identical(colnames(data$values),all_bands))
  if (meta$kind[i]=="count") stopifnot(sum(unlist(data$grid))==qc$unique[i])
  data$values[panel$row+1L, ,drop=FALSE]
}
i <- which(meta$kind=="count")[1]
j <- which(meta$kind=="track")[1]
print(meta[c(i,j),c("name","stage","gt","collection","kind","lib")])
print(head(cbind(panel[c("row","chrom","center")],count=read_library(i)[,"core"],
                 track_mean=read_library(j)[,"core"])))

# 2. Keep individual libraries in their declared order. This permits
# a comparison on entirely different dates after the screen is fixed.
libraries <- parallel::mclapply(seq_len(nrow(meta)),read_library,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(libraries,is.matrix,TRUE))
if (length(bad)) stop(meta$name[bad[1]]," ",libraries[[bad[1]]])
names(libraries) <- meta$name
for (zone in all_bands) {
  signals <- lapply(libraries,function(x) x[,zone])
  x <- data.frame(row=panel$row,signals,check.names=FALSE)
  stopifnot(identical(names(x)[-1],meta$name),!anyNA(x))
  saveRDS(x,file.path(panel_root,paste0("chromatin_",zone,".rds")))
  cat(zone,nrow(x),"locations and",length(signals),"libraries\n")
}
write_precise(meta,file.path(joint_tables,"band_libraries.tsv"))
cat("Saved individual signals in",panel_root,"\n")
