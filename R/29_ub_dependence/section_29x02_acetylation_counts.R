# 29_ub_dependence/section_29x02_acetylation_counts.R
# Are the same active H3K27ac positions measured directly in every H3K27me3 library?
# Unit    one retained paired template at a central or near summit, checked against genes and independent control sites
# Inputs  29x01 flat cohort, 29c12 measurements and coding segments, 20b P12 and retained adult template files
# Outputs 29_ub_dependence/tables/ flat_early and flat_adult counts and verified denominators
# From research/R in mariner_env run
# Rscript 29_ub_dependence/section_29x02_acetylation_counts.R

library(data.table)
setDTthreads(1L)
source("29_coding/fragment_counts.R")
out <- "29_ub_dependence/tables"
coding <- "29_coding/tables"
pairs <- Sys.getenv("BAP1_PAIR_DIR")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
d <- fread(file.path(out,"flat_positions.tsv.gz"))
core <- readRDS("29_joint/tables/matched_relative.rds")
bodies <- fread(file.path(coding,"coding_segments.tsv.gz"))
queries <- fread(file.path(coding,"count_sites.tsv.gz"))
methods <- c("map30","unique","mono","all")
stopifnot(all(d$epi_ac & !d$epi_me3),!anyDuplicated(d$landmark),nrow(core)==4752L)
previous <- match(core$landmark,queries$landmark)
stopifnot(all(queries$chrom[previous]==core$chrom & queries$center[previous]==core$center))

# 29x02.1  Keep both independent classes of count checks ----
# The 4,001 bp acetylation intervals and their 1,001 bp
# centers are overlapping queries. The earlier ub positions
# are control measurements, separate from the tested panel.
windows <- function(x,radius,label)
  x[,.(chrom,start=center-radius,end=center+radius+1L,id=landmark,scope=label)]
regions <- rbind(windows(d,2000L,"local"),windows(d,500L,"near"),windows(core,2000L,"check"),
                 bodies[,.(chrom,start,end,id,scope)])
stopifnot(!anyDuplicated(regions,by=c("scope","id","start","end")),all(regions$end>regions$start))
show <- regions[scope %in% c("local","near")]
print(regions[,.N,by=scope])
write_precise(show,file.path(out,"acetylation_bounds.tsv.gz"))

# 29x02.2  Count midpoints at the left central base of even spans ----
# For each scope and chromosome also count one position with a
# direct predicate. The whole autosome contributes to the depth.
count_library <- function(sample) {
  path <- if (sample$assay=="early") file.path(pairs,paste0(sample$key,".parquet")) else sample$path
  if (sample$assay=="adult") stopifnot(fingerprint(path)==sample$sha256)
  x <- as.data.table(read_parquet(path,c("ch","left","span","mapq")))
  stopifnot(nrow(x)==sample$expected,!is.unsorted(x$ch))
  first <- findInterval(0:19,x$ch)
  y <- matrix(0L,nrow(regions),length(methods),dimnames=list(NULL,methods))
  depth <- setNames(integer(length(methods)),methods)
  checks <- 0L
  for (j in 1:19) {
    a <- x[seq.int(first[j]+1L,first[j+1L])]
    f <- eligible_templates(a)
    i <- which(regions$chrom==autos[j])
    z <- regions[i]
    test <- z[,.I[.N%/%2L+1L],by=scope]$V1
    for (method in methods) {
      valid <- f$flags[[method]]
      depth[method] <- depth[method]+sum(valid)
      midpoint <- sort.int(f$mid[valid],method="radix")
      measured <- at_midpoints(midpoint,z)
      checks <- checks+check_rows(a,valid,z,measured,test)
      y[i,method] <- measured
    }
  }

  # 29x02.3  Require every prior ub control and gene-width bound ----
  old <- readRDS(file.path(coding,"counts",paste0(sample$key,".rds")))
  for (method in methods) {
    stopifnot(depth[method]==old$depths[method],
      all(y[regions$scope=="check",method]==old$values$sites[previous,paste0(method,"_local")]))
    for (scope in c("coding","ref_clean","ref_raw")) {
      n <- sum(y[regions$scope==scope,method])
      stopifnot(n>0L,n<=depth[method])
    }
    stopifnot(all(y[regions$scope=="local",method]>=y[regions$scope=="near",method]))
  }
  cat(sample$key,checks,"direct checks and",nrow(core),"registered summits\n")
  list(values=y[seq_len(nrow(show)),],depth=depth,checks=checks)
}
for (stage_label in c("early","adult")) {
  s <- fread(file.path(coding,"libraries.tsv"),colClasses=list(character="collection"))[assay==stage_label][order(condition,rep)]
  stopifnot(identical(s$condition,rep(c("ctrl","mut"),each=4L)),all(s$rep==rep(1:4,2L)))
  by_library <- parallel::mclapply(seq_len(nrow(s)),function(i)count_library(s[i]),mc.cores=workers,mc.preschedule=FALSE)
  bad <- which(vapply(by_library,inherits,TRUE,"try-error"))
  if (length(bad)) stop("Failed library ",s$key[bad[1L]],": ",by_library[[bad[1L]]])
  info <- s[,.(key,label,condition,rep,role,path,sha256,expected,age,sex,collection)]
  info[,checks:=vapply(by_library,function(a)a$checks,0)]
  info[,core_sites:=nrow(core)]
  tables <- list()
  for (method in methods) {
    info[,(method):=vapply(by_library,function(a)a$depth[[method]],0)]
    values <- do.call(cbind,lapply(by_library,function(a)a$values[,method]))
    colnames(values) <- s$key
    tables[[method]] <- cbind(show[,.(scope,landmark=id)],as.data.table(values),mode=method)
  }
  prefix <- file.path(out,paste0("flat_",stage_label,"_"))
  write_precise(info,paste0(prefix,"sources.tsv"))
  write_precise(rbindlist(tables),paste0(prefix,"counts.tsv.gz"))
}
cat("Saved both ages in",out,"\n")
