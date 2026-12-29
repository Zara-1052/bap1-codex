# Rscript verification/rna/check_94n01_05.R in mariner_env from research/R.
source("verification/rna/scale_checks.R")
checks <- raw <- list()
lib <- read_scale("libraries.tsv")
keys <- read_target("public_metadata.tsv","../investigations/fragments/results")
keys <- subset(keys,grepl("^H2AK119ubLate(Ctrl|Mut)[0-9]$",public_name))
key <- c("public_name","run_accession","collection_date","age","sex")
checks$keys <- compare_sheet(lib[key],keys[key],"twelve library identities")
meta <- read_scale("background_bins_libraries.tsv")
offsets <- read_scale("background_bins.tsv")
checks$factors <- compare_sheet(meta,read_target("background_bins_libraries.tsv"),"library factors",
                               atol=1e-10,rtol=1e-10)
checks$date <- compare_sheet(offsets,read_target("background_bins.tsv"),"date contrasts",
         atol=1e-10,rtol=1e-10,signed=c("x_rle","x_tmm","x_median"))
for (name in c("background_bins.tsv","background_bins_libraries.tsv"))
  raw[[name]] <- part4(paste("source replay",name),readLines(file.path(replay,name)),
                       readLines(file.path(validation,"results",name)))
bins <- readRDS(file.path(tables,"bin_eligibility.rds"))
counts <- readRDS(file.path(tables,"fragment_bins.rds"))
rle <- readRDS(file.path(tables,"reference_bins.rds"))
partial <- read_scale("fragment_remainders.tsv")
indexes <- list()
for (id in names(bins)) {
  d <- bins[[id]]
  indexes[[id]] <- split(seq_len(nrow(d)),d$chr)
  masks <- read_npz(file.path(replay,paste0("mask_",id,".npz")))
  for (chr in chromosomes) {
    tag <- paste(id,chr,"mask")
    raw[[tag]] <- part4(tag,d$keep[indexes[[id]][[chr]]],masks[[chr]])
  }
  ref <- read_npz(file.path(replay,paste0("rle_",id,".npz")))
  align <- list(counts=t(counts[[id]][d$keep,]),positive=rle[[id]]$positive,
              geo=rle[[id]]$log_mean,sf=rle[[id]]$summary$rle_sf)
  for (field in names(ref)) {
    tag <- paste(id,"RLE",field)
    tol <- if (field %in% c("counts","positive")) 0 else 1e-10
    raw[[tag]] <- part4(tag,align[[field]],ref[[field]],tol)
  }
}
# Each chromosome has one additional bin reserved in the direct replay.
for (i in seq_len(nrow(lib))) {
  srr <- lib$run_accession[i]
  y <- read_npz(file.path(replay,paste0(srr,".npz")))
  stopifnot(length(y)==length(chromosomes)*length(widths))
  for (id in names(bins)) for (chr in chromosomes) {
    extra <- partial$remainder[partial$library==lib$public_name[i] & partial$width==as.integer(id) &
                              partial$chr==chr]
    x <- counts[[id]][indexes[[id]][[chr]],i]
    tag <- paste(id,srr,chr)
    raw[[tag]] <- part4(tag,c(x,extra),y[[paste0("w",id,"_",chr)]])
  }
}
pairs <- read_scale("trimmed_pairs.tsv")
y <- read_target("tmm.tsv",replay)
checks$pairs <- compare_sheet(pairs,y,"TMM pair and tie boundaries",atol=1e-10,rtol=1e-10,signed="factor")
z <- readRDS(file.path(tables,"trimmed_bins.rds"))
for (j in seq_along(z)) {
  y <- read_npz(file.path(replay,paste0("tmm",j,".npz")))
  for (field in names(y)) {
    tag <- paste(j,"trim",field)
    tol <- if (field %in% c("keep","selected")) 0 else 1e-12
    raw[[tag]] <- part4(tag,z[[j]][[field]],y[[field]],tol,sign_test=field=="m")
  }
}
pooled <- readRDS(file.path(tables,"pooled_bins.rds"))
for (id in names(pooled)) {
  ref <- read_npz(file.path(replay,paste0("pooled_",id,".npz")))
  for (field in names(ref)) {
    tag <- paste(id,"pooled",field)
    raw[[tag]] <- part4(tag,pooled[[id]][[field]],ref[[field]])
  }
}
sibling <- subset(read_scale("sibling_offsets.tsv"),version=="original")
wide <- "../reviews/opus_audit/norm_compare/results/adult_offsets_wide.tsv"
header <- read.delim(wide,header=FALSE,nrows=2,colClasses="character")
reported <- read.delim(wide,header=FALSE,skip=3)
names(reported) <- c("method",paste(header[1,-1],header[2,-1],sep="__"))
i <- match(sibling$method,reported$method)
j <- match(paste0("H2AK119ub__",sibling$date),names(reported))
expected <- vapply(seq_along(i),function(k) as.numeric(reported[i[k],j[k]]),numeric(1))
raw$sibling <- part4("M4a and M5",sibling$chapter_24,expected,1e-10)
scale_summary(checks,"01_05")
scale_summary(raw,"01_05_bins")
