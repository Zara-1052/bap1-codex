# 94_scale_review/section_94n05_date_offsets.R
# How large a mutant/control change in total reads per genome do the background bins imply?
# Unit    One adult collection date, with one or two libraries per genotype.
# Inputs  94n02 fragment counts, 94n03 RLE results, 94n04 within-date TMM approximations.
# Outputs 94_scale_review/tables/{background_bins.tsv,pooled_bins.rds,
#         average_offsets.tsv,sibling_offsets.tsv}.
# From research/R run
# Rscript 94_scale_review/section_94n05_date_offsets.R

source("94_scale_review/scale_inputs.R")
counts <- readRDS(file.path(tables,"fragment_bins.rds"))
reference <- readRDS(file.path(tables,"reference_bins.rds"))
pairs <- read_scale("trimmed_pairs.tsv")
dates <- sort(unique(pairs$date))

# 1. Positive x means a larger mutant total per genome. RLE compares
# mean log2(depth / size factor) by genotype. The paired and pooled
# calculations estimate a typical change in share, so x reverses sign.
estimate_date <- function(id,date) {
  info <- reference[[id]]
  lib <- info$summary
  d <- lib[lib$collection_date==date,]
  controls <- d[d$genotype=="ctrl",]
  cases <- d[d$genotype=="mut",]
  pair <- pairs[pairs$date==date & pairs$width==as.integer(id),]
  stopifnot(nrow(pair)==nrow(controls)*nrow(cases))
  rle <- mean(cases$log2_depth_over_sf)-mean(controls$log2_depth_over_sf)
  tmm <- -mean(pair$factor)
  x <- counts[[id]][info$index,,drop=FALSE]
  mo <- rowSums(x[,cases$library,drop=FALSE])
  co <- rowSums(x[,controls$library,drop=FALSE])
  keep <- mo>0L & co>0L
  changes <- log2((mo[keep]/sum(mo))/(co[keep]/sum(co)))
  center <- median(changes)
  record <- data.frame(width=as.integer(id),date,n_ctrl=nrow(controls),n_mut=nrow(cases),
       x_rle=rle,x_tmm=tmm,median_bin_share_change=center,x_median=-center)
  list(record=record,mo=mo,co=co,keep=keep)
}
first <- estimate_date("15000",dates[1])
print(first$record)
print(head(data.frame(mut=first$mo,ctrl=first$co,positive=first$keep)))

# 2. Give each date one vote regardless of library number. The
# extremes below are observed date ranges, not confidence limits.
estimates <- list()
for (width in widths) for (date in dates) {
  id <- paste(width,date,sep="_")
  estimates[[id]] <- if (!length(estimates)) first else estimate_date(as.character(width),date)
}
offsets <- do.call(rbind,lapply(estimates,"[[","record"))
print(offsets)
average <- lapply(widths,function(w) {
  d <- offsets[offsets$width==w,]
  do.call(rbind,lapply(c("x_rle","x_tmm","x_median"),function(field)
    data.frame(width=w,method=field,dates=nrow(d),mean=mean(d[[field]]),
               low=min(d[[field]]),high=max(d[[field]]),all_positive=all(d[[field]]>0))))
})
save_scale(offsets,"background_bins.tsv")
saveRDS(estimates,file.path(tables,"pooled_bins.rds"))
print(do.call(rbind,average))
save_scale(do.call(rbind,average),"average_offsets.tsv")

# 3. The separate comparison in chapter 24 has different depth,
# eligibility and trimming conventions. Compare both its original and
# the exact half-readable revision with the present 10 kb calculation.
paths <- c(original=normalization,exact=file.path(normalization,"exact"),
           workbook=file.path("23_peak_coordinates/tables/24_normalization/exact"))
methods <- c(x_rle="M5_median_ratio_bins10k",x_tmm="M4a_tmm_bins10k")
ten <- subset(offsets,width==10000L)
comparisons <- list()
for (version in names(paths)) {
  y <- read_scale("adult_offsets_wide.tsv",paths[[version]])
  for (field in names(methods)) {
    cols <- paste0("H2AK119ub__",ten$date)
    method <- methods[[field]]
    value <- as.numeric(y[y$method==method,cols])
    stopifnot(length(value)==nrow(ten),!anyNA(value))
    comparisons[[paste(version,field)]] <- data.frame(version,date=ten$date,method,
             this_review=ten[[field]],chapter_24=value,difference=ten[[field]]-value)
  }
}
differences <- do.call(rbind,comparisons)
print(differences,row.names=FALSE)
save_scale(differences,"sibling_offsets.tsv")
cat("Saved all date estimates and the chapter 24 comparisons in",tables,"\n")
