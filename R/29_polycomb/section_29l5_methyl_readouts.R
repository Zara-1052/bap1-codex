# 29_polycomb/section_29l5_methyl_readouts.R
# Which outcomes were reserved before matching H3K27me1 and H3K36me2 profiles?
# Unit    one active summit and one held library, with separate linear and log response scales
# Inputs  29l0 sites and RNA, 29ms05 midpoint panels, 29w01 metadata, 10 RNA library identities
# Outputs 29_polycomb/tables/connected/ methyl_readouts.rds, readout_libraries.tsv and exact_site_rates.tsv.gz
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29l5_methyl_readouts.R

library(data.table)
setDTthreads(1L)
source("29_coding/block_measurements.R")
out <- "29_polycomb/tables/connected"
rna <- "29_polycomb/tables/window_rna"
markers <- "29_marker_signals/tables"
input <- readRDS(file.path(out,"four_input.rds"))
d <- input$sites
genes <- fread("10_rna/tables/public_rnaseq_biology.tsv",colClasses="character")
reserved <- c(3L,5L,6L,7L)
labels <- paste0("RNAseqLate",rep(c("Ctrl","Mut"),each=7L),1:7)

# 29l5.1  Follow the same two H3K27me3 ages under two count rules ----
# The pooled ratio uses rates before the logarithm. The mean
# log comparison adds a fixed 0.25 CPM at each summit.
observations <- list()
for (policy in c("map30","unique")) for (age in c("early","adult")) {
  measured <- readRDS(file.path(markers,paste0("counts_",age,".rds")))
  x <- measured$measurements[[policy]]
  s <- measured$meta
  stopifnot(identical(rownames(x$n),d$landmark),identical(s$condition,rep(c("ctrl","mut"),each=4L)))
  rate <- sweep(x$n*1e6,2L,x$total,"/")
  if (policy=="map30") {
    known <- input$signals[[paste0(age,"_cpm")]]
    stopifnot(all(rate==cbind(known[,1L,],known[,2L,])))
  }
  tag <- paste0(policy,"_",age)
  meta <- s[,.(key,condition,collection=as.character(collection),sex)]
  observations[[paste0(tag,"_ratio")]] <- list(outcome=age,mode=policy,scale="ratio",values=rate,meta=meta)
  observations[[paste0(tag,"_meanlog")]] <- list(outcome=age,mode=policy,scale="meanlog",
                                               values=historical_log(rate+.25),meta=meta)
}
print(observations$map30_adult_ratio$meta)

# 29l5.2  Retain all fourteen RNA columns for inspection, using only the reserved eight ----
# Keep exact 4,001 bp coverage and overlapping 25 kb log CPM
# separate. Only the broad value is already on the response scale.
counts <- fread(file.path(rna,"window_rna_counts.tsv.gz"))[region=="local"]
depth <- as.data.table(tsv_decimal(file.path(rna,"window_rna_metadata.tsv")))[match(labels,sample)]
positions <- counts[match(d$landmark,landmark)]
stopifnot(identical(positions$chrom,d$chrom),all(positions$start==d$center-2000L),all(depth$effective>0))
exact <- sweep(as.matrix(positions[,..labels]),2L,1e6/depth$effective,"*")
broad <- readRDS(file.path(out,"rna_by_site.rds"))
stopifnot(identical(broad$landmark,d$landmark),identical(colnames(broad$broad),labels),
          max(abs(historical_log(exact+.25)-broad$exact))<1e-10)
write_precise(cbind(d[,.(landmark,chrom,center)],as.data.table(exact)),file.path(out,"exact_site_rates.tsv.gz"))
held <- c(reserved,7L+reserved)
s <- genes[match(labels[held],public_name)]
s[,collection:=paste(age_days,sex,birth_date,collection_date,sep="_")]
s[,key:=public_name]
stopifnot(identical(s$collection[1:4],s$collection[5:8]),identical(s$condition,rep(c("ctrl","mut"),each=4L)),
    max(abs(rowMeans(broad$broad[,7L+reserved]-broad$broad[,reserved])-d$held_rna))<1e-10)
meta <- s[,.(key,condition,collection,sex)]
print(meta)
observations$rna_exact_ratio <- list(outcome="rna_exact",mode="held",scale="ratio",values=exact[,held],meta=meta)
observations$rna_exact_meanlog <- list(outcome="rna_exact",mode="held",scale="meanlog",values=broad$exact[,held],meta=meta)
observations$rna_25kb <- list(outcome="rna_25kb",mode="held",scale="meanlog",values=broad$broad[,held],meta=meta)
assignment <- rbindlist(lapply(observations,function(x)cbind(
  data.table(outcome=x$outcome,mode=x$mode,scale=x$scale),x$meta)))
write_precise(assignment,file.path(out,"readout_libraries.tsv"))
saveRDS(list(landmark=d$landmark,profiles=observations),file.path(out,"methyl_readouts.rds"))
cat("Saved",length(observations),"assay and scale combinations in",out,"\n")
