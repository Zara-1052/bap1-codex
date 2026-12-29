# 29_polycomb/section_29l0_measurement_inputs.R
# What measurements determine the four H3K27me1 by H3K36me2 groups?
# Unit    A 4,001 bp active H2AK119ub-gain window and its condition-specific observations.
# Inputs  29a3 locations, 29c06 and 29c11, 29k02, 29w01 and 29w03, 03a–b and 34b.
# Outputs 29_polycomb/tables/connected/ four_input.rds, sample keys, covariates and DNA analysis rosters.
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29l0_measurement_inputs.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/anchor_regions.R")
source("29_coding/block_measurements.R")
root <- "29_polycomb/tables"
out <- file.path(root,"connected")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
library_dir <- "29_coding/tables"
d <- fread(file.path(root,"eligibility/active_sites.tsv.gz"))
timing <- fread(file.path(library_dir,"timing_candidates.tsv.gz"),na.strings="NA")
catalog <- fread(file.path(library_dir,"libraries.tsv"),na.strings="NA")
sites <- fread(file.path(library_dir,"count_sites.tsv.gz"))
k36 <- fread("29_k36/tables/k36_metadata.tsv")
fasta <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10.fa")
rna_dir <- file.path(root,"window_rna")
rna <- as.data.table(tsv_decimal("34_regional/tables/rna_bin_logcpm.tsv.gz"))
windows <- fread(file.path(rna_dir,"window_rna_counts.tsv.gz"))[region=="local"]
metadata <- as.data.table(tsv_decimal(file.path(rna_dir,"window_rna_metadata.tsv")))
hidden <- as.data.table(tsv_decimal(file.path(rna_dir,"mask_units.tsv.gz")))[panel=="summit"]
control <- c(1L,2L,4L)
held <- c(3L,5L,6L,7L)
labels <- paste0("RNAseqLate",rep(c("Ctrl","Mut"),each=7L),1:7)
stopifnot(!anyDuplicated(d$landmark),!anyDuplicated(sites$landmark),all(d$candidate))

# 29l0.1  Use the exact 4 kb and 1 kb measurements separately ----
# The outer boundaries of a called H2AK119ub peak are distinct
# from these two centred windows. Compute each condition's average
# of individual log2(1 + signal) values, then subtract in that scale.
at_sites <- function(radius) {
  panel <- as.data.table(read_panel("ub",radius))
  z <- panel[match(d$row,row)]
  stopifnot(!anyDuplicated(panel$row),all(z$chrom==d$chrom & z$center==d$center))
  z
}
local <- at_sites("local")
near <- at_sites("near")
stopifnot(all(local$end-local$start==4001L),all(near$end-near$start==1001L))
profile <- function(panel,mark,condition) {
  ids <- primary_tracks(mark,condition)
  values <- as.matrix(panel[,..ids])
  stopifnot(ncol(values)>0L,all(is.finite(values)))
  rowMeans(log2(values+1))
}
for (mark in c("ub","ac","atac")) {
  for (scope in c("local","near")) {
    values <- if (scope=="local") local else near
    prefix <- paste0(if (scope=="near") "n_" else "",mark)
    a <- profile(values,mark,"ctrl")
    b <- profile(values,mark,"mut")
    d[,(paste0(prefix,"_c")):=float32(a)]
    d[,(paste0(prefix,"_d")):=float32(b-a)]
  }
}
d[,lnwidth:=log1p(width)]
d[,lntss:=log1p(tss_dist)]
d[,lnref:=log1p(near$nref)]
span <- GenomicRanges::GRanges(near$chrom,IRanges::IRanges(near$start+1L,near$end))
bases <- Rsamtools::scanFa(fasta,param=span)
d[,gc:=float32(as.numeric(Biostrings::letterFrequency(bases,"GC"))/(near$end-near$start))]
visibility <- hidden[match(d$landmark,key)]
stopifnot(all(visibility$chrom==d$chrom),all(visibility$bp==4001L))
d[,hidden:=visibility$hidden_fraction]
d[,baseline_k:=0]
print(d[1:3,.(landmark,chrom,center,ub_c,ub_d,ac_c,ac_d,n_ub_d,n_ac_d,hidden)])

# 29l0.2  Derive local and 25 kb RNA from disjoint sets of libraries ----
# Hold four replicate numbers per genotype outside matching. The
# 25 kb signal uses the original edgeR offset. The exact local count
# instead uses the same depth followed by addition of 0.25 CPM.
meta <- metadata[match(labels,sample)]
anchors <- d[,.(chrom,start=(center%/%25000L)*25000L)]
idx <- rna[anchors,on=c("chrom","start"),which=TRUE]
j <- match(d$landmark,windows$landmark)
stopifnot(!anyNA(idx),!anyNA(j),identical(labels,meta$sample),
  all(windows$chrom[j]==d$chrom & windows$start[j]==d$center-2000L))
broad <- as.matrix(rna[idx,..labels])
precise <- historical_log(sweep(as.matrix(windows[j,..labels]),2L,1e6/meta$effective,"*")+.25)
d[,initial_rna:=rowMeans(broad[,control])]
held_response <- rowMeans(broad[,held+7L]-broad[,held])
d[,held_rna:=held_response]
d[,window_ctrl:=rowMeans(precise[,control])]
follow <- data.table(held_local_ctrl=rowMeans(precise[,held]),held_broad_ctrl=rowMeans(broad[,held]),
    held_rna_local=rowMeans(precise[,held+7L]-precise[,held]),held_rna_broad=d$held_rna)
saveRDS(list(landmark=d$landmark,exact=precise,broad=broad,control=control,held=held),
        file.path(out,"rna_by_site.rds"))

# 29l0.3  Keep site, condition and replicate as separate axes ----
# Each retained fragment was counted at the left of the two
# middle bases for even spans, with both mates at MAPQ >= 30.
# Use uncollapsed counts here. All libraries supply their full
# high-quality autosomal denominator, including outside the peaks.
as_panel <- function(matrix) {
  per_condition <- ncol(matrix)%/%2L
  stopifnot(ncol(matrix)==2L*per_condition)
  aperm(array(matrix,dim=c(nrow(matrix),per_condition,2L)),c(1L,3L,2L))
}
i <- match(d$landmark,sites$landmark)
stopifnot(all(sites$chrom[i]==d$chrom & sites$center[i]==d$center))
signals <- list(landmark=d$landmark,chrom=d$chrom,center=d$center)
libraries <- list()
for (label_name in c("me1","early","adult","ac")) {
  s <- catalog[assay==label_name]
  stopifnot(all(s$rep==rep(seq_len(nrow(s)/2L),2L)))
  values <- vapply(s$key,function(id) {
    x <- readRDS(file.path(library_dir,"counts",paste0(id,".rds")))
    stopifnot(x$sample$key==id)
    x$values$sites[i,"map30_local"]
  },integer(nrow(d)))
  depth <- fread(file.path(library_dir,paste0("fragment_depth_",label_name,".tsv")))
  stopifnot(identical(depth$key,s$key))
  cpm <- sweep(values*1e6,2L,depth$map30,"/")
  signals[[paste0(label_name,"_counts")]] <- as_panel(values)
  signals[[paste0(label_name,"_cpm")]] <- as_panel(cpm)
  signals[[paste0(label_name,"_log")]] <- as_panel(historical_log(cpm+.25))
  libraries[[label_name]] <- s[,.(assay,key,condition,rep,age,sex,collection=as.character(collection),source_sha=sha256)]
  cat(label_name,ncol(values),"libraries and",sum(values),"peak-region fragment memberships\n")
}
signals$m <- signals$me1_log
follow[,ac_control_counts:=rowMeans(signals$ac_cpm[,1,])]
follow[,ac_mutant_counts:=rowMeans(signals$ac_cpm[,2,])]

# 29l0.4  Register the K36 assays by animal and column ----
# This comparison uses all six pairs, including the corrected S8
# label. Chromatin scores are plotting intensities on their own scale.
for (tag in c("k","k36me3")) {
  mark_name <- if (tag=="k") "H3K36me2" else "H3K36me3"
  s <- k36[mark==mark_name][order(condition,rep)]
  matrix <- as.matrix(local[,s$track,with=FALSE])
  panel <- as_panel(historical_log(matrix+1))
  signals[[tag]] <- panel
  label_name <- if (tag=="k") "k36me2" else "k36me3"
  d[,(paste0(label_name,"_ctrl")):=rowMeans(panel[,1,])]
  d[,(paste0(label_name,"_change")):=rowMeans(panel[,2,]-panel[,1,])]
  y <- s[,.(condition,rep,sex,animal_tag=tag,birth_YYMMDD,file=plot)]
  y[,assay:=tag]
  y[,key:=s$track]
  libraries[[tag]] <- y
}
samples <- rbindlist(libraries,fill=TRUE,use.names=TRUE)
samples[,group_index:=as.integer(condition=="mut")]
samples[,sample_index:=rep-1L]
stopifnot(!anyDuplicated(samples$key),nrow(samples)==58L)
print(samples[,.(samples=.N),by=.(assay,condition)])
write_precise(samples,file.path(out,"libraries.tsv"))
write_precise(d,file.path(out,"measurement_covariates.tsv.gz"))
write_precise(follow,file.path(out,"follow.tsv.gz"))
write_precise(d[,.(landmark,chrom,center)],file.path(out,"joint_sites_all.tsv.gz"))
write_precise(timing,file.path(out,"timing_genes.tsv.gz"))
saveRDS(list(sites=d,follow=follow,samples=samples,signals=signals),file.path(out,"four_input.rds"))
cat("Saved four-group measurements and timing keys in",out,"\n")
