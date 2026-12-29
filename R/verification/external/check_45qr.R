# Rscript verification/external/check_45qr.R
# Full binary identity for all autosomes and independent Tabix queries.
# The historical difference columns use rounded 10- or 11-digit targets.
# Compare estimates and signed errors within 2e-10 points plus export rounding.
source("verification/core/compare.R")
source("45_acquisition/direct_windows.R")
source("shared/age_effects.R")
source("shared/formats.R")
tables <- "45_acquisition/tables"
reference <- "../reviews/acquisition"
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
pools <- dna_pools()
files <- file.path(repos,ifelse(pools$stage=="P12","bigwig/quant_CG","quant_CG_adult"),
                    paste0(pools$sample_id,".genome.modc_quant.tsv.gz"))
data.table::setDTthreads(1L)
ev <- list(inputs=compare_tables(file.path(tables,"direct_sources.tsv"),file.path(reference,"sources.tsv"),"raw_merge"),
           windows=compare_tables(file.path(tables,"windows_checked.tsv"),file.path(reference,"windows_checked.tsv"),"fixed_bins"))
for (name in c("age_checks","matched_checks")) {
  file <- paste0(name,".tsv")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(reference,file))
  keys <- intersect(c("early","late","sex","group"),names(y))
  ev[[name]] <- compare_tables(x,y,name,keys,setdiff(names(y),c(keys,"n","n_original","age_membership")),2e-10,5.1e-11)
  stopifnot(max(abs(as.matrix(x[grep("_error$",names(x))]))) < .05)
}
np <- reticulate::import("numpy",convert=FALSE)
checks <- list()
for (k in 1:19) {
  chr <- paste0("chr",k)
  x <- read_direct_windows(chr)
  rng <- np$random$default_rng(as.integer(1347+k))
  picks <- array_from_file(rng$choice(as.integer(length(x$n)),size=12L,replace=FALSE))
  at <- sort(unique(c(1L,picks+1L,which.max(x$n),length(x$n))))
  start <- x$start[at]
  windows <- GenomicRanges::GRanges(as.character(k),IRanges::IRanges(start-3L,start+504L))
  read_one <- function(file) {
    lines <- Rsamtools::scanTabix(file,param=windows)
    data <- data.table::fread(text=paste(unique(unlist(lines)),collapse="\n"),header=FALSE,sep="\t")
    stopifnot(all(data$V1==k),all(data$V8=="."))
    den <- data$V3+data$V6
    valid <- which(den>0)
    stopifnot(all(den<=data$V7),!anyDuplicated(data$V2))
    list(pos=data$V2[valid]-1L,values=100*as.matrix(data[valid,c("V3","V4","V5")])/den[valid])
  }
  raw <- lapply(files,read_one)
  common <- Reduce(intersect,lapply(raw,"[[","pos"))
  errors <- vapply(seq_along(at),function(j) {
    p <- common[common>=start[j] & common<start[j]+500]
    stopifnot(length(p)==x$n[at[j]])
    rates <- unlist(lapply(raw,function(d) colMeans(d$values[match(p,d$pos),,drop=FALSE])),use.names=FALSE)
    max(abs(rates-x$rates[at[j], ]))
  },numeric(1))
  stopifnot(max(errors)<1e-5)
  checks[[chr]] <- data.frame(chrom=chr,start,n=x$n[at],max_abs=errors)
  cat(chr,length(at),"probes,",max(errors),"maximum absolute difference from float32\n")
}
data.table::fwrite(do.call(rbind,checks),"verification/external/45q_probes.tsv",sep="\t")
save_comparison(do.call(rbind,ev),"verification/external/45qr.tsv")
