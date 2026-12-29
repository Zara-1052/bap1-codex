# 61_state_mixture/section_61b_insertions.R
# How does insertion signal change when we move from DNA windows to atlas elements?
# Unit: one library's count in one region for one fragment rule.
# Inputs: 20b ATAC pairs, 45l,u sites, 61a atlas and sample key.
# Outputs: 61_state_mixture/tables/insertions/*.rds, count_checks.tsv, endpoint_recount.tsv.
# Working directory: research/R
# Rscript 61_state_mixture/section_61b_insertions.R

source("shared/formats.R")
source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/atac_insertions.R")
out <- "61_state_mixture/tables"
insertions <- file.path(out,"insertions")
dir.create(insertions,recursive=TRUE,showWarnings=FALSE)
fragment_dir <- Sys.getenv("BAP1_PAIR_DIR",file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),
                                                     "retained/fragments/original"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
bulk <- read.delim(file.path(out,"bulk.tsv"))
elements <- readRDS(file.path(out,"elements.rds"))
tiles <- readRDS("45_acquisition/tables/windows.rds")
summits <- readRDS("45_acquisition/tables/ring_early_only.rds")
sizes <- read.delim("04_reference/tables/sequence.tsv")
data.table::setDTthreads(1L)
stopifnot(identical(bulk$name,bulk_names))

# 1. Count independently at both the published 501 bp reference and the source sites.
# A tile is even-width with a right-exclusive boundary. A summit includes its center
# and the same number of bases on both sides, including the two outermost bases.
intervals <- function(x,left,right) {
  data.frame(id=seq_len(nrow(x))-1L,chrom=x$chrom,start=x$center-left,end=x$center+right)
}
sets <- list(elements=intervals(elements,250L,251L),tiles=intervals(tiles,250L,250L),
             tiles_kb=intervals(tiles,500L,500L),ring=intervals(summits,200L,201L),
             ring_kb=intervals(summits,500L,501L))
regions <- do.call(rbind,lapply(names(sets),function(label) data.frame(panel=label,sets[[label]])))
print(table(regions$panel,regions$end-regions$start))
print(head(regions))

# 2. For a single preparation the same molecule can supply two shifted points.
# The alternate assays keep duplicate endpoints, count a midpoint, restrict
# fragment length or count unshifted outer bases. None adds biological replicates.
count_library <- function(name) {
  path <- file.path(fragment_dir,paste0(name,".parquet"))
  hash <- digest::digest(file=path,algo="sha256",serialize=FALSE)
  pairs <- read_parquet(path,c("ch","left","span","mapq"))
  stopifnot(!is.unsorted(pairs$ch),min(pairs$ch)==1L,max(pairs$ch)==19L)
  ends <- c(0L,cumsum(tabulate(pairs$ch,19L)))
  count <- matrix(NA_integer_,nrow(regions),length(assays),dimnames=list(NULL,assays))
  qc <- list()
  recount <- integer(nrow(elements))
  for (j in 1:19) {
    chr <- autosomes[j]
    i <- which(regions$chrom==chr)
    selected <- (ends[j]+1L):ends[j+1L]
    x <- count_chromosome_insertions(pairs[selected,],regions[i,],sizes$length[sizes$chrom==chr])
    count[i,] <- x$counts
    qc[[chr]] <- data.frame(name=name,chrom=chr,x$qc)
    recount[elements$chrom==chr] <- x$recount
  }
  qc <- do.call(rbind,qc[sort(names(qc))])
  for (stat in c("proper","q30","unique","short")) {
    if (sum(qc[[stat]])!=bulk[[stat]][bulk$name==name]) stop(name," depth differs for ",stat)
  }
  stopifnot(!anyNA(count))
  summary <- data.frame(library=name,n=length(recount),
    identical=sum(count[regions$panel=="elements","end"]==recount),
    unique_fragments=sum(qc$unique),counts=sum(recount),clear=sum(recount[elements$clear]),
    anchor=sum(recount[elements$clear & elements$away]))
  cat(name,summary$unique_fragments,"unique fragments,",summary$counts,"atlas insertions\n")
  list(count=count,qc=qc,summary=summary,sha256=hash)
}
# Run count_library("ATACctrl1") to inspect this library by chromosome.
by_library <- parallel::mclapply(bulk_names,count_library,mc.cores=workers,mc.preschedule=FALSE)
names(by_library) <- bulk_names
errors <- vapply(by_library,function(x) !is.list(x),TRUE)
if (any(errors)) stop(bulk_names[which(errors)[1]]," ",by_library[[which(errors)[1]]])
print(head(by_library[["ATACctrl1"]]$qc))
write_precise(do.call(rbind,lapply(by_library,"[[","qc")),file.path(out,"count_checks.tsv"))
write_precise(do.call(rbind,lapply(by_library,"[[","summary")),file.path(out,"endpoint_recount.tsv"))
write_precise(data.frame(library=bulk_names,paired_sha256=vapply(by_library,"[[","","sha256"),
  source_sha256=bulk$source),file.path(out,"pair_hashes.tsv"))

# 3. Recover the previous 1 kb midpoint totals before comparing insertion rules.
kb <- vapply(by_library,function(x) x$count[regions$panel=="tiles_kb","mid"],integer(nrow(tiles)))
cpm <- sweep(kb,2,bulk$unique/1e6,"/")
control <- log2(rowMeans(cpm[,!mutant])+.25)
change <- log2(rowMeans(cpm[,mutant])+.25)-control
stopifnot(all(rowSums(kb)==tiles$atac_pool),max(abs(control-tiles$atac_c))<2e-6,
          max(abs(change-tiles$atac_d))<2e-6)
cat("Agreement with 45l at",nrow(kb),"midpoints. Largest log2 difference",max(abs(change-tiles$atac_d)),"\n")
for (panel in names(sets)) {
  i <- regions$panel==panel
  for (rule in if (panel=="elements") assays else c("end","mid")) {
    values <- vapply(by_library,function(x) x$count[i,rule],integer(sum(i)))
    saveRDS(data.frame(id=regions$id[i],values),file.path(insertions,paste0(panel,"_",rule,".rds")))
  }
}
cat("Saved region counts to",insertions,"\n")
