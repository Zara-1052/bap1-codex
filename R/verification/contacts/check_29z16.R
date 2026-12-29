# A sensitivity with no historical solution. Check every recorded-assignment
# effect against 29z14–15. Check alternate effects and both interval
# endpoints using a direct Welch t test on independently extracted values.
source("verification/contacts/compare.R")
source("shared/measurements.R")
out <- "29_contacts/tables"
identity <- "29_polycomb/tables/identity"
labels <- fread("02_chromatin_signals/identity/assignments.tsv")
estimates <- fread(file.path(out,"zic_early_effects.tsv"))
keys <- c("kind","mark","left","right","scale")
checks <- list()
get_individual <- function(file,type) {
  x <- fread(file.path(out,file))[stage=="early" & mark %in% c("zac","zub")]
  x[,.(kind=type,mark,left=region,right="individual",scale="log1p",n=2L*n_per_group,
       ctrl=control,mut=mutant,effect,low,high)]
}
sites <- fread(file.path(out,"zic_summit_comparison.tsv"))[stage=="early" & mark %in% c("zac","zub")]
region <- fread(file.path(out,"zic_mark_sides.tsv"))[age=="early" & mark %in% c("zac","zub")]
recorded <- rbind(get_individual("zic_summit_effects.tsv","summit"),get_individual("zic_effects.tsv.gz","named"),
       sites[,.(kind="summit",mark,left,right,scale,n,ctrl,mut,effect,low,high)],
       region[,.(kind="named",mark,left=region,right=ref,scale=measure,n,ctrl,mut,effect=delta,low,high)])
checks$recorded <- check_columns(estimates[version=="recorded"],recorded,"baseline",keys,tolerance=5e-13,exact="n")
d <- readRDS(file.path(out,"zic_tracks.rds"))
s <- readRDS(file.path(out,"zic_summit_libraries.rds"))
adjusted <- readRDS(file.path(out,"zic_recalibrated.rds"))
site_ids <- readRDS(file.path(identity,"query_keys.rds"))
summit_index <- match(s$row,site_ids[panel=="ub_local",row])
i <- which(site_ids$panel=="ub_local")[summit_index]
repeat_means <- readRDS(file.path(identity,"means_ub_local.rds"))
stopifnot(all(repeat_means$row[summit_index]==s$row))
profiles <- readRDS(file.path(out,"zic_early_profiles.rds"))
# 29z12 held each 50 bp value before taking a mean. 29b4 instead
# integrated each rebalanced track across all chromosome bins.
tiles <- d[region=="tile"]
tile_index <- tiles$start%/%1000L+1L
for (field in names(adjusted)) {
  id <- sub("^[^_]+_","",field)
  option <- sub("_.*","",field)
  matrix <- readRDS(file.path(identity,paste0("tiles_",id,".rds")))[["chr9"]]
  observed <- adjusted[[field]][d$region=="tile"]
  checks[[field]] <- check_columns(list(value=float32(observed)),list(value=matrix[tile_index,option]),field)
}
versions <- unique(estimates[version!="recorded",version])
for (setting in versions) {
  group <- sub("_rescaled$","",setting)
  for (antibody in c("zac","zub")) {
    track <- labels[which(labels[[group]]==antibody)]
    ids <- track$track
    mut <- track$condition=="mut"
    named <- as.matrix(d[,..ids])
    summit <- as.matrix(s[,..ids])
    if (endsWith(setting,"_rescaled")) {
      for (id in ids) {
        feature <- paste(group,id,sep="_")
        if (!feature %in% names(adjusted)) next
        named[,id] <- adjusted[[feature]]
        summit[,id] <- readRDS(file.path(identity,paste0("windows_",id,".rds")))[i,group]
      }
    }
    effect <- function(y) rowMeans(log2(1+y[,mut]))-rowMeans(log2(1+y[,!mut]))
    field <- paste0("e_",antibody,"_d")
    checks[[paste(setting,antibody)]] <- check_columns(
      list(summit=float32(effect(summit))),list(summit=repeat_means[[setting]][[field]][summit_index]),
      paste(setting,antibody,"summit means"))
    checks[[paste(setting,field)]] <- check_columns(
      list(profile=float32(effect(named))),list(profile=profiles[[setting]][[field]]),
      paste(setting,antibody,"profile means"))
    wanted <- estimates[version==setting & mark==antibody]
    for (type in c("summit","named")) {
      q <- wanted[kind==type]
      x <- if (type=="summit") summit else named
      sites <- if (type=="summit") s$region else d$region
      alternate <- rbindlist(lapply(seq_len(nrow(q)),function(j) {
        a <- x[match(q$left[j],sites),]
        paired <- q$right[j]!="individual"
        if (paired) {
          b <- x[match(q$right[j],sites),]
          value <- switch(q$scale[j],log1p=log2((1+a)/(1+b)),native=a-b,ratio=log2(a/b))
        } else value <- log2(1+a)
        ci <- t.test(value[mut],value[!mut])$conf.int
        data.table(effect=mean(value[mut])-mean(value[!mut]),low=ci[1],high=ci[2])
      }))
      # The independent t test uses double log2 and moments for the
      # float32 summit panel. Six operations on heights up to five
      # log units give an absolute bound of a few parts in 10^6.
      name <- paste(setting,antibody,type,"Welch")
      checks[[name]] <- check_columns(q,alternate,name,tolerance=if (type=="summit") 4e-6 else 1e-11)
      for (f in names(alternate)) {
        a <- q[[f]]
        b <- alternate[[f]]
        stopifnot(identical(is.na(a),is.na(b)),identical(sign(a[!is.na(a)]),sign(b[!is.na(b)])))
      }
    }
  }
}
write_comparisons(checks,"29z16.tsv")
