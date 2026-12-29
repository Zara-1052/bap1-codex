# Rscript verification/rna/check_65_cross_models.R (mariner_env).
# HISTONE_EDGE=lab uses original counts. HISTONE_EDGE=bed uses an independent
# endpoint subtraction and the last occupied BED base in the quiet mask.
source("verification/rna/crossmark_checks.R")
coordinate <- match.arg(Sys.getenv("HISTONE_EDGE","lab"),c("lab","bed"))
source_fits <- file.path(replay,if (coordinate=="lab") "models" else "corrected_models")
audit_counts <- if (coordinate=="lab") file.path(replay,"audit") else file.path(replay,"corrected/audit")
lab <- read_cross("lab_rows.tsv.gz")
metadata <- read.delim(file.path(audit_counts,"results/library_sizes.tsv"))
quiet <- read.delim(file.path(audit_counts,"results/class_shares_libraries.tsv"))
ledger <- list()

# 1. Independently match the panel and library order against source
# counts. The edgeR test object no longer retains its raw counts, so
# check the exact input to that fit before comparing all its outputs.
inputs <- function(name,quality) {
  folder <- file.path(cross,"models",paste(coordinate,quality,sep="_"),name)
  x <- readRDS(file.path(folder,"input.rds"))
  panel <- panels[panels$analysis==name,]
  source <- metadata[metadata$mark==panel$mark,]
  source <- source[order(source$genotype,source$date,source$sample),]
  file <- if (quality=="q0") paste0("scratch/counts_",panel$peakset,"_mapq0.tsv.gz") else
    paste0("results/counts_",panel$peakset,".tsv.gz")
  counts <- read_cross(file,audit_counts)
  table <- read_cross(basename(panel$file),dirname(panel$file))
  table <- table[table$seqnames %in% paste0("chr",1:19),]
  key <- interval_id(table$seqnames,table$start,table$end)
  check(data.frame(peak_id=x$lab$peak_id,x$y),counts[match(key,counts$peak_id),c("peak_id",source$sample)],
        paste(name,quality,"model inputs"))
  if (quality=="q15") {
    key <- if (coordinate=="lab") "quiet" else "quiet_bed"
    check(data.frame(sample=x$samples$sample,total=x$samples[[key]]),
       data.frame(sample=source$sample,total=quiet$quiet[match(source$sample,quiet$sample)]),
       paste(name,quality,"remote library sizes"))
  }
  list(x=x,folder=folder)
}
# 2. Preserve model order within source script and sample column order
# within each fit. Test all raw values, signs, zero probabilities,
# filtered rows and decisions, retaining a worst key for every column.
check_fit <- function(x,fit,source,i,arm) {
  reference <- readRDS(file.path(source_fits,source,sprintf("fit_%03d.rds",i)))
  tag <- paste(source,i,x$panel$analysis,x$quality,arm)
  stopifnot(fit$engine==reference$engine,identical(colnames(fit$design),colnames(reference$design)),
            identical(rownames(fit$design),x$samples$sample))
  if (source!="quiet") stopifnot(identical(rownames(fit$design),rownames(reference$design)))
  check(as.data.frame(fit$design),as.data.frame(reference$design),paste(tag,"design"))
  if (fit$engine=="DESeq2") {
    stopifnot(identical(names(fit$size),names(reference$size)),identical(colnames(x$y),colnames(reference$counts)))
    if (!startsWith(source,"review")) stopifnot(identical(rownames(x$y),rownames(reference$counts)))
    stopifnot(identical(unname(x$y),unname(reference$counts)))
    check(data.frame(size=fit$size),data.frame(size=reference$size),paste(tag,"offsets"))
    stopifnot(identical(names(fit$threshold),names(reference$threshold)))
    if (!is.null(reference$threshold))
      check(data.frame(cut=fit$threshold),data.frame(cut=reference$threshold),paste(tag,"independent filter"))
  } else {
    stopifnot(identical(rownames(fit$size),rownames(reference$size)))
    check(fit$size,reference$size,paste(tag,"offsets"))
  }
  check(data.frame(dispersion=fit$dispersion),data.frame(dispersion=reference$dispersion),
        paste(tag,"dispersion"),atol=1e-9,rtol=1e-9)
  observed <- fit$values
  expected <- reference$values
  if (source %in% c("q0","q15")) stopifnot(identical(rownames(observed),rownames(expected)))
  observed$peak_id <- expected$peak_id <- x$lab$peak_id
  prob <- intersect(names(expected),c("pvalue","padj","PValue","FDR"))
  stats <- setdiff(names(expected),prob)
  check(observed[stats],expected[stats],paste(tag,"estimates"),key="peak_id",atol=1e-9,rtol=1e-9,
       signed=c("logFC","log2FoldChange","stat"))
  check(observed[c("peak_id",prob)],expected[c("peak_id",prob)],paste(tag,"tails"),key="peak_id",
        atol=0,rtol=1e-8,hits=prob,signed=prob)
  ledger[[length(ledger)+1L]] <<- data.frame(source,index=i,analysis=x$panel$analysis,
     quality=x$quality,arm,engine=fit$engine,features=nrow(expected),
     same_values=identical(unname(as.matrix(observed[setdiff(names(observed),"peak_id")])),
                           unname(as.matrix(expected[setdiff(names(expected),"peak_id")]))),
     same_dispersions=identical(as.numeric(fit$dispersion),as.numeric(reference$dispersion)))
}

# 3. Match each of the 192 calls recorded in source order. Crossed
# models, the quiet post hoc analysis, the like-for-like DESeq2 rerun
# and the later reviewer use distinct denominator definitions.
qname <- if (coordinate=="lab") "quiet" else "quiet_bed"
for (branch in c("q15","q0","quiet","alternative","review","review_filtered")) {
  i <- 0L
  review_case <- startsWith(branch,"review")
  panel_ids <- if (review_case) c(2,1) else if (branch=="alternative") 1:4 else 1:6
  qualities <- if (review_case) c("q15","q0") else if (branch=="q0") "q0" else "q15"
  for (id in panel_ids) for (quality in qualities) {
    name <- panels$analysis[id]
    if (branch %in% c("q15","q0")) {
      d <- inputs(name,quality)
      x <- d$x
      fits <- readRDS(file.path(d$folder,"factorial.rds"))
      arms <- names(fits)
    } else {
      folder <- file.path(cross,"models",paste(coordinate,quality,sep="_"),name)
      x <- readRDS(file.path(folder,"input.rds"))
      if (review_case) {
        file <- if (branch=="review") "specificity_unfiltered.rds" else "specificity_filtered.rds"
        fits <- readRDS(file.path(folder,file))
        arms <- names(fits)
      } else {
        fits <- readRDS(file.path(folder,"bulk.rds"))
        arms <- if (branch=="quiet") paste0("E_",qname,c("_g","_dg")) else
          c("D_full_g","D_full_dg",paste0("D_",qname,c("_g","_dg")),"D_bg_g","D_bg_dg")
      }
    }
    for (arm in arms) {
      i <- i+1L
      check_fit(x,fits[[arm]],branch,i,arm)
    }
    cat(branch,name,quality,i,"source fits compared so far\n")
  }
  stopifnot(i==length(list.files(file.path(source_fits,branch),pattern="^fit_")))
}
matches <- do.call(rbind,ledger)
stopifnot(nrow(matches)==192L)
print(with(matches,table(engine,same_values,same_dispersions)))
write_precise(matches,file.path("verification/rna",paste0("65_cross_fit_identity_",coordinate,Sys.getenv("CHECK_SUFFIX",""),".tsv")))
report_cross(paste0("models_",coordinate))
