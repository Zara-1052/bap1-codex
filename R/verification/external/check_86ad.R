# Rscript verification/external/check_86ad.R
# Exact single-interval values, including all original flags and
# missingness, and exact held selection ordered IDs. For sums and
# mean-centered cross-products allow 1e-10 absolute. Add 5.01e-10
# relative for 10-significant-digit summaries.
source("verification/core/compare.R")
source("shared/formats.R")
source("86_chemical_balance/pool_changes.R")
data.table::setDTthreads(1L)
old <- "../investigations/discordance/results"
previous <- "../investigations/discordance/logs/before_denominators"
capture <- "verification/external/iterations/86"
read_capture <- function(stem) read_parquet(file.path(capture,paste0(stem,".parquet")))
tests <- list()
for (unit in c("genes","peaks")) {
  d <- read_chemistry(unit)
  raw <- read_parquet(file.path(old,paste0(unit,"_chemistry.parquet")))
  tests[[unit]] <- compare_tables(d,raw,unit)
}
groups <- readRDS(file.path(chemistry_tables,"groups.rds"))
held <- readRDS(file.path(chemistry_tables,"split_members.rds"))
signature <- function(x) digest::digest(charToRaw(paste0(x,"\n",collapse="")),algo="sha256",serialize=FALSE)
for (version in c("","initial_")) {
  key <- if (version=="") "current" else "earlier"
  ids <- read_tsv(file.path(capture,paste0(version,"ids.tsv")))
  hash <- lapply(seq_len(nrow(ids)),function(i) {
    s <- ids[i, ]
    if (s$task=="eligible") return(groups[[paste(s$unit,s$group)]])
    held[[paste(s$unit,s$group,s$task,s$details)]]
  })
  stopifnot(length(hash)==length(groups)+length(held),all(lengths(hash)>0))
  observed <- ids
  observed$sha <- vapply(hash,signature,"")
  observed$n <- lengths(hash)
  tests[[paste0(key,"_groups")]] <- compare_tables(observed,ids,paste(key,"groups"))
  name <- paste0(version,"composition")
  d <- read_tsv(file.path(chemistry_tables,paste0(name,".tsv")))
  columns <- c("mean","genome_lo","genome_hi",pool_labels)
  labels <- c("unit","group","metric")
  tests[[name]] <- compare_tables(d,read_capture(name),name,labels,columns,1e-10)
  path <- if (version=="") old else previous
  tests[[paste0(key,"_printed")]] <- compare_tables(d,file.path(path,"composition.tsv"),
                                    paste(name,"text"),labels,columns,1e-10,5.01e-10)
  split <- read_tsv(file.path(chemistry_tables,"composition_splits.tsv"))
  ids <- c("unit","group","selection","training","minimum","metric")
  tests[[paste0(key,"_split")]] <- compare_tables(split,read_capture(paste0(version,"composition_splits")),
                                    paste(key,"held changes"),ids,c("mean","median"),1e-10)
}
tests$split <- compare_tables(split,file.path(old,"composition_splits.tsv"),"reported held changes",
                               ids,c("mean","median"),1e-10)
for (line in readLines(file.path(previous,"checksums.tsv"))) {
  path <- file.path(dirname(old),substring(line,67L))
  stopifnot(digest::digest(file=path,algo="sha256",serialize=FALSE)==substr(line,1L,64L))
}
a <- read_tsv(file.path(chemistry_tables,"composition.tsv"))
b <- read_tsv(file.path(chemistry_tables,"initial_composition.tsv"))
stopifnot(identical(a[setdiff(names(a),"before")],b[setdiff(names(b),"before")]),
          all((a$before!=b$before)==(a$group=="all_clean")))
print(unique(a[a$before!=b$before,c("unit","group","before","n")]))
stopifnot(!any(read_tsv(file.path(chemistry_tables,"split_thresholds.tsv"))$nonzero_near))
save_comparison(do.call(rbind,tests),"verification/external/86ad.tsv")
