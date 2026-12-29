source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
source("29_polycomb/anchor_regions.R")
source("29_polycomb/landmark_signals.R")
source("29_polycomb/flank_tiles.R")
source("29_polycomb/early_signal_sets.R")
out <- identity_dir
windows <- readRDS(file.path(out,"query_keys.rds"))
changed <- unique(changed_ids$track)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
# Independently apply the 02d labels using ordinary R arithmetic.
# Exact missingness, signs of meaningful effects, order, labels and
# denominators. Two ulps at a binary32 boundary cover the different
# elementary log2 and the direct instead of cumulative flank mean.
# Track near-zero sign differences explicitly.
compare_alternatives <- function(packed,original,id,measurements) {
  options <- names(packed)[-1L]
  details <- list()
  for (version in options) {
    code <- sub("_rescaled$","",version)
    d <- original
    if (grepl("rescaled",version)) {
      for (track in changed_ids[version==code,track])
         d[,track] <- measurements[[track]][,code]
    }
    for (label in c("zac","zub")) {
      ids <- assignments[[code]]==label & !is.na(assignments[[code]])
      ctrl <- d[,ids & assignments$condition=="ctrl",drop=FALSE]
      mut <- d[,ids & assignments$condition=="mut",drop=FALSE]
      stopifnot(ncol(ctrl)==4L,ncol(mut)==if (code=="exclude") 3L else 4L)
      a <- rowMeans(log2(ctrl+1))
      b <- rowMeans(log2(mut+1))
      expected <- cbind(c=a,lc=rowMeans(ctrl),m=b,lm=rowMeans(mut),d=b-a,ld=rowMeans(mut)-rowMeans(ctrl),av=(a+b)/2)
      observed <- as.matrix(packed[[version]][,paste0("e_",label,"_",colnames(expected)),with=FALSE])
      err <- abs(expected-observed)
      bad <- which(xor(is.na(expected),is.na(observed)) | err>2e-7*(1+abs(expected)),arr.ind=TRUE)
      if (nrow(bad)) {print(head(bad));stop("Inspect ",id," ",label," ",version)}
      details[[paste(version,label)]] <- data.table(panel=id,version,mark=label,n=nrow(d),
          largest=max(err,na.rm=TRUE),missing=sum(is.na(expected)),
          changed_sign=sum(sign(expected)!=sign(observed),na.rm=TRUE),
          changed_above_1e_12=sum(sign(expected)!=sign(observed) & abs(expected)>1e-12,na.rm=TRUE))
    }
  }
  rbindlist(details)
}
profiles <- setNames(lapply(changed,function(track) readRDS(file.path(out,paste0("windows_",track,".rds")))),changed)
local_comparison <- function(name) {
  i <- which(windows$panel==name)
  packed <- readRDS(file.path(out,paste0("means_",name,".rds")))
  stopifnot(identical(packed$row,windows$row[i]))
  args <- strsplit(name,"_",fixed=TRUE)[[1L]]
  x <- read_panel(args[1L],args[2L])
  x <- as.matrix(x[match(packed$row,x$row),early_keys])
  observed <- lapply(profiles,function(d) d[i,,drop=FALSE])
  compare_alternatives(packed,x,name,observed)
}
results <- parallel::mclapply(unique(windows$panel),local_comparison,mc.cores=workers,mc.preschedule=FALSE)
stopifnot(all(vapply(results,is.data.frame,TRUE)))
local <- rbindlist(results)
print(local[,.(cells=sum(n)*7,max_error=max(largest),total_sign_changes=sum(changed_sign))])
rm(profiles)
gc()
# Directly collect all flank tiles at five distributed sites per
# chromosome. Check exact adequate and tile weights separately in b3.
tiles <- setNames(lapply(changed,function(track) readRDS(file.path(out,paste0("tiles_",track,".rds")))),changed)
anchors <- rbindlist(lapply(names(panels),function(label)
  readRDS(file.path("29_polycomb/tables/landmarks",paste0(label,"_anchor.rds")))[eligible==TRUE,.(landmark,chrom,center)]))
masks <- readRDS("29_coding/tables/masks.rds")
flank_comparison <- function(chr) {
  x <- read_tiles(chr)
  usable <- clear_of_masks(x,masks) & x$end-x$start==1000L
  d <- anchors[chrom==chr]
  sample <- floor(seq(1L,nrow(d),length.out=5L))
  v <- lapply(c("k3_5","k6_10","k11_50"),function(k) {
    bounds <- ring_boundaries[ring==k]
    indices <- lapply(d$center[sample],function(pos) {
      dist <- abs(x$start%/%1000L-pos%/%1000L)
      which(dist>=bounds$low & dist<=bounds$high & usable)
    })
    direct <- function(y) do.call(rbind,lapply(indices,function(i) colMeans(y[i,,drop=FALSE])))
    original <- direct(as.matrix(x[,early_keys]))
    fresh <- lapply(tiles,function(z) direct(z[[chr]]))
    packed <- readRDS(file.path(out,paste0("means_",k,"_",chr,".rds")))
    stopifnot(identical(packed$landmark,d$landmark))
    packed[-1L] <- lapply(packed[-1L],function(y) y[sample])
    compare_alternatives(packed,original,paste(k,chr,sep="_"),fresh)
  })
  cat(chr,"flank alternatives checked\n")
  rbindlist(v)
}
f <- parallel::mclapply(autos,flank_comparison,mc.cores=workers,mc.preschedule=FALSE)
stopifnot(all(vapply(f,is.data.frame,TRUE)))
all <- rbind(local,rbindlist(f))
print(all[,.(fields=sum(n)*7,largest=max(largest),changed_sign=sum(changed_sign),
             above_1e_12=sum(changed_above_1e_12)),by=.(version,mark)])
stopifnot(sum(all$changed_above_1e_12)==0L)
write_precise(all,"verification/chromatin/fields/29b45_profiles.tsv")
