# Rscript verification/external/check_48fgh.R
# Exact split identities, membership, signs and threshold decisions.
# Allow 1e-12 absolute for normalized weights and 2e-9 points + 5.1e-10
# relative for chromosome sums, t quantiles and ten-digit released results.
source("verification/core/compare.R")
source("shared/formats.R")
source("shared/precision.R")
source("48_inside_genes/block_contrasts.R")
out <- Sys.getenv("BAP1_BLOCK_OUTPUT","48_inside_genes/blocks")
label <- Sys.getenv("BAP1_BLOCK_SUMMARY_CHECK","48fgh")
old <- "../investigations/inside_genes/results"
replay <- "verification/external/48f_replay"
data.table::setDTthreads(1L)
x <- readRDS(file.path(out,"block_weights.rds"))
z <- read_npz(file.path(replay,"weights.npz"))
stopifnot(all(x$block==z$blocks),identical(names(x$weights),z$names),
          length(x$assigned)==36L,nrow(x$roles)==36L)
ev <- list()
# The comma in an assignment separates two pair IDs. Explicit
# text columns avoid automatic interpretation as a decimal comma.
read_roles <- function(path) data.table::fread(path,sep="\t",dec=".",data.table=FALSE,
     colClasses=list(character=c("selected","control","checked")),na.strings="NA")
ev$roles <- compare_tables(x$roles,read_roles(file.path(replay,"roles.tsv")),"roles","split")
compare_weights <- function(a,b,name) {
  stopifnot(length(a)==dim(b)[1])
  do.call(rbind,lapply(seq_along(a),function(j) {
    as_table <- function(y) data.frame(high=y[,1],low=y[,2],high_selected=y[,1]>0,low_selected=y[,2]>0)
    compare_tables(as_table(a[[j]]),as_table(b[j,, ]),paste(name,names(a)[j]),NULL,c("high","low"),1e-12)
  }))
}
ev$model <- compare_weights(x$weights,z$models,"model")
ev$split <- compare_weights(x$assigned,z$split,"assignment")
sets <- read_tsv(file.path(out,"block_eligibility.tsv.gz"))
sets$high <- sets$low <- NA_real_
id <- c("driver","model","rule","unit","block")
for (d in split(seq_len(nrow(sets)),interaction(sets$driver,sets$model,sets$rule,sets$unit,drop=TRUE))) {
  w <- x$weights[[paste(sets$driver[d[1]],sets$model[d[1]])]]
  stopifnot(all(sets$block[d]==x$block))
  ok <- sets$keep[d]
  a <- normalize_blocks(w,ok)
  sets$high[d[ok]] <- a[,1]
  sets$low[d[ok]] <- a[,2]
}
members <- read_parquet(file.path(replay,"membership.parquet"))
ev$selection <- compare_tables(sets[names(members)],members,"selection",id,c("high","low"),1e-12)
changes <- list()
for (name in c("effects","primary_per_gene","primary_pools","all_assignments","index_21")) {
  file <- paste0(name,".tsv",if (name=="primary_per_gene") ".gz" else "")
  read_values <- if (name=="all_assignments") read_roles else read_tsv
  q <- read_values(file.path(out,file))
  r <- read_values(file.path(old,file))
  keys <- switch(name,effects=c("driver","model","unit","rule","stage","form"),primary_per_gene="id",
     primary_pools=c("offset","feature"),all_assignments="split",index_21="panel")
  exact <- c(keys,"genes","blocks","n_dyads","negative","positive","more_than_one","less_than_negative_one",
      "gene_bp","offset","batch","selected","checked","control","assigned","validation","control_only")
  fields <- setdiff(names(r)[vapply(r,is.numeric,TRUE)],exact)
  stopifnot(!anyDuplicated(q[keys]),!anyDuplicated(r[keys]))
  ev[[name]] <- compare_tables(q,r,name,keys,fields,2e-9,if (name %in% c("effects","primary_per_gene")) 5.1e-10 else 1e-12)
  both <- merge(q,r,by=keys)
  stopifnot(nrow(both)==nrow(q))
  for (k in fields) {
    a <- both[[paste0(k,".x")]]
    b <- both[[paste0(k,".y")]]
    ix <- which(sign(a)!=sign(b))
    if (length(ix)) changes[[paste(name,k)]] <- data.frame(table=name,field=k,actual=a[ix],expected=b[ix],
                                     key=apply(both[ix,keys,drop=FALSE],1,paste,collapse="|"))
  }
}
flips <- dplyr::bind_rows(changes)
if (nrow(flips)) {
  print(head(flips))
  write_precise(flips,paste0("verification/external/",label,"_signs.tsv"))
}
save_comparison(do.call(rbind,ev),paste0("verification/external/",label,".tsv"))
stopifnot(nrow(flips)==0)
