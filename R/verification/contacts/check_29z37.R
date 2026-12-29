# Require exact coordinates, sample keys, missing values, raw measurements,
# ordering counts, tail ranks and decisions. O/E and log ratios are sums
# or means of at most dozens of terms, with at most 5e-12 rounding.
# Student quantiles use different native solvers in R and SciPy. Allow
# 2e-9 absolute plus 2e-10 relative only at these interval endpoints.
source("verification/contacts/compare.R")
reference <- "../investigations/polycomb/results"
out <- "29_contacts/tables"
checks <- list()
locations <- fread(file.path(out,"zic_regions_p7.tsv"))
checks$regions <- check_columns(locations,fread(file.path(reference,"zic_regions_p7.tsv")),"P7 clusters")
pixels <- fread(file.path(out,"zic_cooler_counts.tsv"))
stopifnot(all(pixels$raw==pixels$stored))
log <- readLines("../investigations/polycomb/logs/zic_contacts.log")
raw <- grep("^direct HDF5 check",log,value=TRUE)
raw <- fread(text=paste(sub("^direct HDF5 check ","",raw),collapse="\n"),header=FALSE,col.names=c("age","sample","N"))
checks$hdf5 <- check_columns(pixels[,.N,by=.(age,sample)],raw,"direct Cooler check")
support <- readRDS(file.path(out,"zic_bins.rds"))$valid
stopifnot(sprintf("valid chr9 bins %d of %d",sum(support),length(support)) %in% log)
distances <- fread(file.path(out,"zic_distances.tsv"))
for (age_name in unique(distances$age)) for (method in unique(distances$scheme)) {
  source <- sprintf("../investigations/contacts/results/expected_%s_%s.tsv.gz",age_name,method)
  d <- fread(source)[chrom=="chr9" & distance_bp %in% (5000*unique(distances$lag))]
  pairs <- d[,.(age,sample,lag=distance_bp/5000,n=n_valid,expected)]
  checks[[paste(age_name,method)]] <- check_columns(distances[age==age_name & scheme==method],pairs,
    paste("checked lags",age_name,method),c("age","sample","lag"),exact="n",tolerance=1e-15)
}
pairs <- c("age","sample","scheme","anchor","partner","flank")
keys <- list(zic_contact_libraries.tsv.gz=pairs,zic_contact_profiles.tsv.gz=c("age","sample","anchor","start"),
  zic_contact_effects.tsv=c("age","scheme","anchor","partner","flank","estimand"),
  zic_contact_interactions.tsv=c("scheme","anchor","partner","flank","estimand"),
  zic_contact_sides.tsv=c("scheme","flank","view","measure","a","b"),
  zic_cage_top.tsv=c("sample","gene"),zic_contact_choices.tsv=c("age","sample"))
strict <- c("npix","nvalid","n_raw","n","min_pixels_raw_sum","gt","lt","days","top_100bp","reads",
            "label_rank","early_gt","early_lt","early_rank_p","adult_gt","adult_lt","adult_rank_p")
for (file in names(keys)) {
  a <- fread(file.path(out,file),na.strings="NA")
  b <- fread(file.path(reference,file),na.strings="NA")
  stopifnot(setequal(names(a),names(b)))
  if (file=="zic_contact_sides.tsv") {
    # Avoid evaluating the two column names as local table variables
    # inside data.table's nested ordering expression in compare.R.
    setnames(a,c("a","b"),c("region_a","region_b"))
    setnames(b,c("a","b"),c("region_a","region_b"))
    keys[[file]][5:6] <- c("region_a","region_b")
  } else stopifnot(identical(a[,keys[[file]],with=FALSE],b[,keys[[file]],with=FALSE]))
  endpoints <- grep("(^|_)(low|high)$",names(a),value=TRUE)
  checks[[file]] <- check_columns(a,b,file,keys[[file]],setdiff(names(b),endpoints),exact=strict,
                                  tolerance=5e-12,relative=1e-14)
  if (length(endpoints)) {
    checks[[paste(file,"limits")]] <- check_columns(a,b,paste(file,"limits"),keys[[file]],endpoints,
                                                      tolerance=2e-9,relative=2e-10)
  }
  aa <- copy(a)
  bb <- copy(b)
  setorderv(aa,keys[[file]])
  setorderv(bb,keys[[file]])
  signed <- union(endpoints,grep("(^effect$|^interaction$|^difference$|_effect$)",names(a),value=TRUE))
  for (field in signed) {
    if (!identical(sign(aa[[field]]),sign(bb[[field]]))) {
      print(aa[sign(aa[[field]])!=sign(bb[[field]])])
      stop("Changed direction for ",field)
    }
  }
}
write_comparisons(checks,"29z37.tsv")
