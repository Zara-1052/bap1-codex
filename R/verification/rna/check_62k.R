# From research/R in mariner_env   Rscript verification/rna/check_62k.R
source("verification/rna/mixture_tables.R")
source("62_mixture_critique/public_dyads.R")
origin <- "../investigations/nanopore/results"
ref <- read62("mm39.tsv",origin)
links <- read62("mapping.tsv",origin)
sources <- read62("methbase_downloads.tsv")
metadata <- read62("mapped_files.tsv")
archive <- read62("mapped_files.tsv",reference62)
checks <- list(check62("methbase_downloads.tsv"),check62("mapped_counts.tsv"))
legacy <- file.path(work,"retained/mixture_critique/mapped")
counts <- read62("mapped_counts.tsv")
reconciliation <- list()
for (chr in autosomes) {
  input <- jsonlite::read_json(file.path(legacy,paste0(chr,".json")),simplifyVector=TRUE)
  oldfile <- file.path(legacy,paste0(chr,".npz"))
  source <- unlist(input$source)
  q <- sources[sources$chrom==chr,]
  stem <- paste0(chr,".npz")
  stopifnot(identical(sha("../reviews/mixture_critique/map_tracks.py"),input$code),
    identical(sha(oldfile),input$product$sha256),sha(oldfile)==archive$sha256[archive$chrom==chr],
    file.size(oldfile)==archive$bytes[archive$chrom==chr],setequal(names(source),q$file),
    all(source[q$file]==q$sha256),length(source)==metadata$source_files[metadata$chrom==chr])
  for (dir in c(reference_dir,map_dir)) {
    file <- file.path(dir,stem)
    if (file.exists(file) && !file.exists(sub("[.]npz$",".rds",file))) {
      meta <- if (dir==reference_dir) ref else links
      stopifnot(sha(file)==meta$sha256[meta$chrom==chr])
    }
  }
  old <- read_npz(oldfile)
  path <- metadata$file[metadata$chrom==chr]
  stopifnot(sha(path)==metadata$sha256[metadata$chrom==chr])
  new <- readRDS(path)
  stopifnot(setequal(names(new),names(old)),identical(as.character(old$ages),age_order),
            identical(new$ages,age_order))
  for (key in setdiff(names(new),"ages")) {
    stopifnot(identical(dim(new[[key]]),dim(old[[key]])),length(new[[key]])==length(old[[key]]))
    reconciliation[[paste(chr,key)]] <- data.frame(chrom=chr,field=key,n=length(new[[key]]),
      different=sum(new[[key]]!=old[[key]]))
  }
  for (age in age_order) {
    d <- counts[counts$chrom==chr & counts$age==age,]
    stopifnot(sum(new$counts[,age,"depth"]>=5L)==d$mapped_five,
              d$mapped_five==input$rows$mapped_five[input$rows$age==age])
  }
  cat(chr,nrow(new$counts),"grid positions\n")
}
result <- do.call(rbind,reconciliation)
write.table(result,"verification/rna/62k_dyads.tsv",sep="\t",quote=FALSE,row.names=FALSE)
stopifnot(sum(result$different)==0L)
print(aggregate(n~field,result,sum))
write_checks(do.call(rbind,checks),"verification/rna/62k.tsv")
