# verification/rna/check_69at01_06.R
# Rscript verification/rna/check_69at01_06.R from research/R in mariner_env
# Exact identities, calls, missing values, classes and log counts. Allow
# 1e-11 for differences between workbook log and standardization routines.
source("shared/formats.R")
source("shared/precision.R")
source("shared/geo_records.R")
proof <- "verification/rna"
original <- "../reviews/age_transfer"
out <- "69_age_transfer/tables"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
replay <- Sys.getenv("GRANULE_SHARED_REPLAY",file.path(proof,"iterations/granule/shared"))
log <- readLines(file.path(original,"recount.log"))
rows <- list()
check <- function(stage,n,err=0,tolerance=0) {
  if (err>tolerance) stop(stage," maximum difference ",err)
  data.frame(stage,cells=n,maximum=err,tolerance)
}
lanes <- read.delim(file.path(out,"age_lanes.tsv"))
expected <- with(lanes,paste(gsm,age,channel,run,blocks,pairs))
stopifnot(identical(expected,grep("^GSM",log,value=TRUE)),
          paste("spots",sum(lanes$pairs),"events",sum(lanes$events)) %in% log)
rows$lane <- check("lane records",nrow(lanes))
files <- read.delim(file.path(out,"workbook_files.tsv"))
for (i in 1:3) stopifnot(any(endsWith(log,paste(files$file[i],files$sha256[i]))))
panel <- read_parquet("../investigations/direction/results/em_panel.parquet")
original_labels <- read.delim("../investigations/em_strands/results/reference_labels.tsv.gz")
original_labels$wide <- as.logical(original_labels$wide)
new_labels <- read.delim("57_em/tables/reference_labels.tsv.gz")
stopifnot(all(new_labels==original_labels))
screen <- readRDS(file.path(out,"normal_screens.rds"))
for (s in names(screen)) {
  stopifnot(identical(as.logical(panel[[paste0("gain",s)]]),screen[[s]]$gain))
}
rows$labels <- check("normal gain flags",nrow(panel)*4L)
x <- readRDS(file.path(out,"design.rds"))
x0 <- read_npz(file.path(replay,"audit_design.npz"))$x
delta <- max(abs(x-x0))
rows$design <- check("workbook design",length(x),delta,1e-11)
for (test in c(abs(x[,2])>=2,abs(x[,2])>=1 & sign(x[,2])*x[,4]>=.5)) stopifnot(!anyNA(test))
stopifnot(all((abs(x[,2])>=2)==(abs(x0[,2])>=2)),
          all((abs(x[,2])>=1 & sign(x[,2])*x[,4]>=.5)==(abs(x0[,2])>=1 & sign(x0[,2])*x0[,4]>=.5)))

# Verify all pair gaps and every classified depth against the independently
# reconciled, merged-sum-checked 58c count arrays, including missing sides.
evoc <- readRDS("58_evoc/tables/strands.rds")
lab <- readRDS(file.path(out,"evoc_pairs.rds"))
meta <- read.delim(file.path(out,"evoc_pool_depth.tsv"))
depth <- evoc[,,"num_modc",]+evoc[,,"num_c",]
minimum <- do.call(pmin,lapply(1:16,function(i) pmin(depth[,1,i],depth[,2,i])))
stopifnot(all(minimum==lab$depth))
for (group in names(lab$gaps)) {
  ids <- meta$sample_id[meta$group==group]
  gap <- function(id) {
    numerator <- evoc[,,c("num_modc","num_mc","num_hmc"),id]
    pct <- 100*numerator/as.vector(depth[,,id])
    pct[!is.finite(pct)] <- NA_real_
    pct[,1,]-pct[,2,]
  }
  expected <- (gap(ids[1])+gap(ids[2]))/2
  observed <- lab$gaps[[group]]
  stopifnot(identical(unname(expected),unname(observed)))
}
rows$lab <- check("lab strand gaps",sum(vapply(lab$gaps,length,0L)))
rows$depth <- check("lab minimum depth",length(minimum))

# At every position with no mapped target, all five methods must record
# zero minimum depth and a missing strand difference for all four channels.
external <- readRDS(file.path(out,"laas_channels.rds"))
membership <- read.delim(file.path(out,"laas_link.tsv.gz"))
stopifnot(identical(membership$chrom,panel$chrom),all(membership$pos0==panel$pos0))
totals <- list()
for (chr in paste0("chr",1:19)) {
  i <- which(panel$chrom==chr)
  source <- read_npz(file.path(work,"retained/granule_dna/panels/all",paste0(chr,".npz")))
  j <- match(panel$pos0[i],source$site)
  stopifnot(identical(j,membership$external_chr_row[i]))
  for (rule in names(external)) {
    counts <- source$counts[match(rule,source$rules),j,,,]
    counts[is.na(counts)] <- 0L
    n <- counts[,,,1]+counts[,,,2]
    top <- counts[,,,2]
    rates <- 100*top/n
    rates[n==0] <- NA_real_
    expected <- rates[,,1]-rates[,,2]
    minimum <- apply(n,1,min)
    stopifnot(identical(unname(expected),unname(external[[rule]]$gap[i,])),
              all(minimum==external[[rule]]$depth[i]),all(minimum==membership[[rule]][i]))
    totals[[length(totals)+1L]] <- data.frame(chr,rule,sites=length(i),matched=sum(!is.na(j)),
             positive=sum(minimum>0),measured_values=sum(is.finite(expected)),missing=sum(is.na(expected)))
  }
}
per_chrom <- do.call(rbind,totals)
rows$laas <- check("external strand gaps",sum(per_chrom$measured_values+per_chrom$missing))
rows$laas_min <- check("external minimum depth",sum(per_chrom$sites))
write_precise(per_chrom,file.path(proof,"69at04.tsv"))

# Restore every selected ID by candidate row number, including all
# cyclic offsets and both states, and compare to the original audit replay.
actual <- read.delim(file.path(out,"chosen_probes.tsv"))
source <- read.delim(file.path(replay,"chosen_probes.tsv"))
names(actual)[match(c("chr","reverse","length"),names(actual))] <- c("ctg","strand","span")
stopifnot(all(actual[names(source)]==source),all(actual$reference=="CG"),
          identical(read.delim(file.path(out,"probes.tsv")),read.delim(file.path(original,"probes.tsv"))))
rows$probe <- check("orientation probes",nrow(source))
x <- readRDS(file.path(out,"chr18_counts.rds"))
y <- read_npz(file.path(work,"retained/granule_dna/panels/all/chr18.npz"))
stopifnot(identical(x$pos,y$site),identical(unname(x$counts),y$counts[1,,,,]))
z <- read.delim(file.path(out,"chr18_support.tsv"))
lines <- readLines(file.path(original,"orientation.log"))
stopifnot(identical(paste("chr18",sub("_"," ",z$library),z$kept,"retained",z$retained),grep("^chr18",lines,value=TRUE)))
rows$chr18 <- check("literal chr18 endpoints",length(x$counts))
print(do.call(rbind,rows))
write_precise(do.call(rbind,rows),file.path(proof,"69at01_06.tsv"))
