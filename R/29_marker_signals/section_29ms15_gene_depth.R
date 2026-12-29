# 29_marker_signals/section_29ms15_gene_depth.R
# Do long and short genes differ in the number of informative H3K27me1 and H3K27me3 fragments?
# Unit    one of 17,936 eligible genes with paired assay counts and library halves
# Inputs  29c12 counts and 29c14b log-ratio profiles before export
# Outputs 29_marker_signals/tables/size/ gene measurements, fourteen eligibility masks and chromosome counts
# From research/R in mariner_env run
# Rscript 29_marker_signals/section_29ms15_gene_depth.R

library(data.table)
setDTthreads(1L)
source("29_marker_signals/repeatability.R")
out <- size_root
dir.create(out,recursive=TRUE,showWarnings=FALSE)
genes <- readRDS("29_coding/tables/coding_model_inputs.rds")
labels <- c("me1","adult")
fields <- c("id","chrom","eligible","expressed","gene_bp","retained_bp","fraction","intact",
   "paired_rna","overlapping_gene","baseMean","me1_mean_count","adult_mean_count",size_columns)
d <- copy(genes[,..fields])

# 29ms15.1  Reproduce the decimal handoff before computing ranks ----
# The 29c13 coefficient export originally used 15 significant
# digits. The later split table was an independent decimal handoff.
# Preserve the exact pre-export values in the earlier chapter.
for (mark in labels) {
  printed <- sprintf("%.15g",genes[[mark]])
  printed[is.na(genes[[mark]])] <- NA_character_
  parsed <- as.data.table(reparse_decimal(data.frame(value=printed)))
  d[,(mark):=as.numeric(parsed$value)]
}
d <- as.data.table(reparse_decimal(d))
d[,long:=gene_bp>=100000L]
d[,co_measured:=is.finite(me1) & is.finite(adult)]
stopifnot(!anyDuplicated(d$id),all(d$eligible))
print(d[,.(n=.N),by=.(long,expressed,co_measured)])

# 29ms15.2  Keep individual counts for the later thinning check ----
# The covariates below are the logs of mean control counts. The
# outcomes are the mean paired changes of within-library log CPM.
observations <- list()
for (mark in labels) {
  prefix <- file.path(study_tables,paste0("coding_",mark,"_"))
  meta <- fread(paste0(prefix,"libraries.tsv"))
  counts <- fread(paste0(prefix,"counts.tsv.gz"))[mode=="map30" & scope=="coding"]
  counts <- counts[match(d$id,id)]
  stopifnot(all(counts$bp==d$retained_bp),identical(counts$id,d$id),
      identical(meta$condition,rep(c("ctrl","mut"),each=4L)),all(meta$rep==rep(1:4,2L)))
  raw <- as.matrix(counts[,meta$key,with=FALSE])
  observations[[mark]] <- list(n=raw,depth=meta$map30)
  changes <- half_changes(raw,meta$map30)
  for (half in names(halves)) {
    column <- paste(mark,"delta",half,sep="_")
    stopifnot(max(abs(changes[,half]-d[[column]]))<1e-8)
    controls <- halves[[half]][1:2]
    value <- historical_log(.5+rowMeans(raw[,controls]))
    d[,(paste(mark,"reads",half,sep="_")):=value]
  }
}

# 29ms15.3  Compare assay support and RNA eligibility explicitly ----
# The first two count filters require expression. The final two
# use only technical counts, regardless of transcript support.
panels <- list(observed=d$co_measured,expressed=d$co_measured & d$expressed,all_expressed=d$expressed,
     no_overlap=d$expressed & d$co_measured & !d$overlapping_gene,
     intact=d$expressed & d$co_measured & d$intact)
for (minimum in c(50,100))
  panels[[paste0("read_",minimum)]] <- d$expressed & d$me1_mean_count>=minimum & d$adult_mean_count>=minimum
for (minimum in c(1,25,100,500,1000))
  panels[[paste0("baseMean_",minimum)]] <- d$co_measured & d$paired_rna & d$baseMean>=minimum
for (minimum in c(5,20))
  panels[[paste0("count_only_",minimum)]] <- d$me1_mean_count>=minimum & d$adult_mean_count>=minimum
stopifnot(!anyNA(unlist(panels)))
print(d[panels$expressed,.(n=.N,me1=median(me1_mean_count),me3=median(adult_mean_count)),by=long])
rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(size_seed)
draws <- reticulate::py_to_r(rng$multinomial(19L,rep(1/19,19L),size=4000L))
colnames(draws) <- paste0("chr",1:19)
stopifnot(all(rowSums(draws)==19L))
write_precise(cbind(d[,.(id)],as.data.table(panels)),file.path(out,"size_membership.tsv.gz"))
saveRDS(list(genes=d,observations=observations,panels=panels,draws=draws),file.path(out,"size_input.rds"))
cat("Saved",nrow(d),"genes and",length(panels),"coverage panels in",out,"\n")
