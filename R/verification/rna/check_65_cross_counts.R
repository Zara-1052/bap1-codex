# Rscript verification/rna/check_65_cross_counts.R (mariner_env).
# Discrete checks on every region, midpoint mask, peak count, bin,
# size, eligibility mask and design. The density correction is isolated.
source("verification/rna/crossmark_checks.R")
source("shared/formats.R")
audit_replay <- file.path(replay,"audit/results")
scratch <- file.path(replay,"audit/scratch")
review_replay <- file.path(replay,"review")
edge <- file.path(replay,"boundary")

# 1. Inputs. Audit fields as originally reported, including missing
# sex-chromosome counts for ATAC. Reviewer metadata in source order.
lib <- as_date_strings(read_cross("library_sizes.tsv"))
for (source in c(audit,audit_replay)) {
  expected <- as_date_strings(read_cross("library_sizes.tsv",source))
  check(lib[names(expected)],expected,paste("libraries",basename(dirname(source))))
}
expected <- as_date_strings(read_cross("libraries.tsv",review_replay))
x <- subset(lib,mark!="ATAC")
x$public_name <- x$sample
x$run_accession <- x$accession
x$collection_date <- x$date
check(x[names(expected)],expected,"review metadata")
mask <- read.delim("65_histones/01_runs/early_ub/direct/full/blacklist.tsv")
reference <- read.table(file.path(audit,"mm10_blacklist_greylistchip.bed"),col.names=names(mask))
check(mask,reference,"one-based mm10 blacklist")
mask_cells <- readRDS(file.path(cross,"midpoint_masks.rds"))
historic <- readRDS(file.path(cross,"chr8_historical_masks.rds"))
python <- read_npz(file.path(edge,"verified_masks.npz"))
for (chr in names(mask_cells)) {
  masks <- if (chr=="chr8") historic else mask_cells[[chr]]
  for (field in names(masks)) {
    key <- paste0(chr,"_",field)
    observed <- as.raw(masks[[field]])
    padded <- c(observed,raw((-length(observed))%%8L))
    bytes <- as.integer(packBits(padded,type="raw"))
    check(data.frame(bits=bytes),data.frame(bits=as.integer(python[[key]])),key)
    stopifnot(identical(masks[[field]][seq_along(mask_cells[[chr]][[field]])],mask_cells[[chr]][[field]]))
  }
}
territory <- aggregate(bp~cls,read_cross("territory.tsv.gz"),sum)
area <- unlist(jsonlite::read_json(file.path(review_replay,"territory_bp.json")))
old <- territory
changes <- read_cross("remote_density_change.tsv")
old$bp[old$cls=="remote"] <- unique(changes$historical_bp)
check(old,data.frame(cls=names(area),bp=as.numeric(area)),"historical 100bp territory",key="cls")
stopifnot(sum(old$bp-territory$bp)==700,all(read_cross("chr8_last_fragments.tsv")$beyond==0L))
grid <- read_cross("grid_15kb.tsv.gz")
check(grid[c("quiet","quiet_bed")],read_cross("quiet.tsv.gz",edge),"every 15kb assignment")
stopifnot(nrow(grid)==164192L)

# 2. Check all Q0 and Q15 counts independently. The auditor did
# not save Q0 and genome bins. Use the clean, segmented Python replay.
peaks <- subset(read_cross("regions.tsv.gz"),autosomal)
classes <- as_date_strings(read_cross("class_counts.tsv"))
counts <- as_date_strings(read_cross("class_counts.tsv",review_replay))
check(subset(classes,mark!="ATAC")[names(counts)],counts,"review 100 bp counts",key=c("sample","mapq"))
for (quality in c("q15","q0")) {
  matrices <- readRDS(file.path(cross,paste0(quality,".rds")))
  stopifnot(identical(colnames(matrices$lab),lib$sample),identical(rownames(matrices$lab),peaks$peak_id))
  delta <- data.frame(peak_id=peaks$peak_id,matrices$lab-matrices$bed)
  check(delta,read_cross(paste0(quality,".tsv.gz"),edge),paste("independent paired ends",quality))
  for (k in c("inK27ac","inK27me3")) {
    b <- peaks[peaks$set==k,]
    panel <- data.frame(b[c("peak_id","chrom","start","end")],matrices$lab[b$peak_id,])
    file <- paste0("counts_",k,if (quality=="q0") "_mapq0.tsv.gz" else ".tsv.gz")
    source <- if (quality=="q0") scratch else audit_replay
    check(panel,read_cross(file,source),paste("replay",k,quality))
    if (quality=="q15") check(panel,read_cross(file,audit),paste("original",k))
  }
  if (quality=="q15") {
    expected <- read_cross("bins_15kb.tsv.gz",scratch)
    check(as.data.frame(matrices$bins),expected,"all Q15 midpoint bins")
  }
  # Independently generated verifier counts include only the lab's
  # autosomal rows, in report order, with all 18 histone libraries.
  for (key in c("4H","4C")) {
    name <- if (key=="4H") "K27ac_inK27me3" else "K27me3_inK27ac"
    expected <- read_cross(paste0("peakcounts_",key,"_",quality,".tsv.gz"),review_replay)
    x <- readRDS(file.path(cross,"models",paste0("lab_",quality),name,"input.rds"))
    d <- x$lab
    d$seqnames <- d$chr
    histones <- setdiff(names(expected),names(d))
    observed <- data.frame(d[intersect(names(expected),names(d))],matrices$lab[d$peak_id,histones])
    check(observed,expected,paste("review",key,quality),hits="FDR",signed="Fold")
  }
}
report_cross("counts")
