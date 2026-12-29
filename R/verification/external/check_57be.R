# Rscript verification/external/check_57be.R
# All discrete outcomes and row sets exact. Protein score standardization
# uses different reductions (1e-12 per design entry). Condition numbers
# below 1e4 and the 1e-8 direct least-squares check motivate a tighter
# 1e-9 coefficient bound here, plus 5.1e-12 relative on 12-digit exports.
source("verification/core/compare.R")
source("shared/formats.R")
source("57_em/strand_model.R")
data.table::setDTthreads(1L)
old <- "../investigations/em_strands/results"
replay <- "verification/external/iterations/58/fits"
data <- em_panel()
x <- read_tsv(file.path(em_tables,"reference_labels.tsv.gz"))
expected <- read_tsv(file.path(old,"reference_labels.tsv.gz"))
expected$wide <- as.logical(expected$wide)
tests <- list(labels=compare_tables(x,expected,"labels"))
grid <- readRDS(file.path(em_tables,"design.rds"))
qr <- readRDS(file.path(em_tables,"workbook_design.rds"))
target <- read_npy(file.path(replay,"design.npy"))
colnames(target) <- colnames(qr) <- colnames(grid)
words <- read_tsv(file.path(em_tables,"independent_words.tsv.gz"))
profile <- read_preferences()
stopifnot(all(words$real==profile$words[data$panel$code+1L]),
          all(words$shifted==profile$words[data$panel$shift+1L]),
          all(words$chrom==data$panel$chrom),all(words$base==data$panel$pos0+1L))
tests$design <- compare_tables(as.data.frame(grid),as.data.frame(target),"design",NULL,strand_terms,1e-12)
tests$qr_design <- compare_tables(as.data.frame(qr),as.data.frame(target),"QR design",NULL,strand_terms,1e-12)
# Test actual zero-based panel indices per fit, including background-only
# selection for the stable group and per-sample versus all-pool support.
keys <- c("group","screen","sample","pair","coverage")
s <- read_tsv(file.path(em_tables,"support.tsv.gz"))
sets <- setNames(lapply(sort(unique(s$screen)),function(code) screen_sites(data$panel,code)),sort(unique(s$screen)))
s$membership <- vapply(seq_len(nrow(s)),function(i) {
  q <- s[i, ]
  w <- em_selection(data,q$sample,sets[[as.character(q$screen)]][[q$group]],q$coverage)
  digest::digest(writeBin(as.integer(w-1L),raw(),size=4L,endian="little"),algo="sha256",serialize=FALSE)
},"")
for (tag in c("support","pools","effects")) {
  z <- read_tsv(file.path(em_tables,paste0(tag,".tsv.gz")))
  ref <- read_parquet(file.path(replay,paste0(tag,".parquet")))
  id <- switch(tag,support=keys,pools=c(keys,"response"),effects="index")
  numeric <- switch(tag,support=c("plus_depth","minus_depth"),pools=c("plus_depth","minus_depth",strand_outputs),
     effects=c("value","genome_lo","genome_hi","pool_lo","pool_hi","loo_min","loo_max",pair_labels))
  stopifnot(!anyDuplicated(z[id]))
  tests[[paste(tag,"text")]] <- compare_tables(z,file.path(old,paste0(tag,".tsv.gz")),paste(tag,"text"),
                                           id,numeric,1e-9,5.1e-12)
  if (tag!="effects") {
    i <- match(do.call(paste,z[keys]),do.call(paste,s[keys]))
    z$membership <- s$membership[i]
    stopifnot(!anyNA(i))
  }
  tests[[tag]] <- compare_tables(z,ref,tag,id,numeric,1e-9)
}
a <- readRDS(file.path(em_tables,"omissions.rds"))
b <- read_npz(file.path(old,"omissions.npz"))
stopifnot(identical(dim(a),dim(b$estimates)),all(dimnames(a)[[2]]==b$pairs))
keys <- expand.grid(index=seq_len(dim(a)[1])-1L,pair=pair_labels,omit=c("full",autosomes),stringsAsFactors=FALSE)
tests$omit <- compare_tables(data.frame(keys,value=as.vector(a)),
   data.frame(keys,value=as.vector(b$estimates)),"omissions",names(keys),"value",1e-9)
q <- read_tsv(file.path(em_tables,"R_fits.tsv"))
id <- c("sample","group","coverage","screen")
fields <- c("constant",strand_terms[-1])
tests$qr <- compare_tables(q,file.path(old,"R_fits.tsv"),"independent QR",id,fields,1e-10)
fits <- read_tsv(file.path(em_tables,"pools.tsv.gz"))
fit <- fits[fits$response=="strand_T", ]
fit$constant <- fit$intercept
k <- match(do.call(paste,q[id]),do.call(paste,fit[id]))
stopifnot(!anyNA(k),!anyDuplicated(k),length(k)==96)
tests$cross <- compare_tables(q,fit[k,names(q)],"QR vs normal equations",id,fields,1e-9)
save_comparison(do.call(rbind,tests),"verification/external/57be.tsv")
