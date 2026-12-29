# 29_position/section_29ps07_reselect_blocks.R
# Do the individual H3K36 tracks select the same two blocks without the fitted orientation profiles?
# Unit    one independently selected block pair per gene, plus withheld K36me2 and K36me3 changes
# Inputs  29c08 block positions, 29k02 K36 sample key, 29tk01 tracks, 29tk05 validations and 29ps03 weights
# Outputs 29_position/tables/ pair_verify held differences and selection checks by split
# From research/R in mariner_env run
# Rscript 29_position/section_29ps07_reselect_blocks.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_position/tables"
coding <- "29_coding/tables"
other <- "29_trimethyl/tables"
blocks <- fread(file.path(coding,"me1_blocks_positions.tsv.gz"),dec=".")
signals <- fread(file.path(other,"tri_positions_blocks.tsv.gz"),dec=".")
metadata <- fread("29_k36/tables/k36_metadata.tsv")
stopifnot(identical(signals$id,blocks$id),all(signals$block==blocks$block),!anyDuplicated(blocks$block))

# 29ps07.1  Keep K36me2 and K36me3 changes in the same animal order ----
# Each change is mutant minus control for that replicate
# number. Compute a difference of library logs at each block.
differences <- list()
for (mark in c("H3K36me2","H3K36me3")) {
  flag <- metadata$mark==mark
  s <- metadata[flag][order(condition,rep)]
  stopifnot(identical(s$condition,rep(c("ctrl","mut"),each=6L)),all(s$rep==rep(1:6,2L)))
  y <- log2(1+as.matrix(signals[,s$track,with=FALSE]))
  if (mark=="H3K36me2")
     stopifnot(max(abs(y-log2(1+as.matrix(blocks[,s$track,with=FALSE]))))<1e-8)
  differences[[mark]] <- y[,7:12]-y[,1:6]
}
indices <- function(text) as.integer(strsplit(text,",",fixed=TRUE)[[1L]])

# 29ps07.2  Reconstruct selection from the two recorded replicate numbers ----
# Preserve within-gene row order at ties. The control and
# validation indices are disjoint from the selecting pair.
for (stage in c("initial","all")) {
  stem <- file.path(out,paste0("pair_shares_",stage,"_"))
  selected <- fread(paste0(stem,"positions.tsv.gz"),dec=".")
  genes <- fread(paste0(stem,"genes.tsv.gz"),dec=".")
  roles <- fread(paste0(stem,"support.tsv.gz"),dec=".")[setting=="sequence_none_raw"]
  keep <- blocks$expressed & blocks$internal & blocks$id %in% genes$id
  stopifnot(nrow(selected)==1451L*36L,nrow(genes)==1451L,!anyDuplicated(genes$id),sum(keep)==11509L)
  by_gene <- split(which(keep),blocks$id[keep])
  rows <- list()
  for (j in 0:35) {
    plan <- roles[split==j]
    q <- selected[split==j]
    stopifnot(nrow(plan)==1L,nrow(q)==1451L,!anyDuplicated(q$gene))
    choose <- indices(plan$selected)
    base <- indices(plan$control)
    test <- indices(plan$checked)
    stopifnot(identical(sort(c(choose,base,test)),1:6))
    contrast <- rowMeans(differences$H3K36me2[,choose])
    high <- vapply(by_gene,function(i)i[which.max(round(contrast[i],10))],integer(1))
    low <- vapply(by_gene,function(i)i[which.min(round(contrast[i],10))],integer(1))
    h <- high[q$gene]
    l <- low[q$gene]
    stopifnot(!anyNA(h),!anyNA(l),all(blocks$block[h]==q$high & blocks$block[l]==q$low))
    withheld <- lapply(differences,function(y) {
       check <- rowMeans(y[,test])
       check[h]-check[l]
    })
    error <- max(abs(withheld$H3K36me2-q$validated))
    stopifnot(error<1e-8)
    rows[[j+1L]] <- data.table(split=j,n=length(h),maximum_error=error,
           H3K36me2=sum(q$sequence_none_raw*withheld$H3K36me2),
           H3K36me3=sum(q$sequence_none_raw*withheld$H3K36me3))
  }

  # 29ps07.3  Average by rotation, then compare the held-pair estimate ----
  # The 29tk05 calculation averaged first over each animal's
  # twelve reserved permutations. Every animal appears equally often.
  held <- rbindlist(rows)
  earlier <- fread(file.path(other,paste0("tri_within_",stage,"_validation.tsv")),dec=".")[
          rule=="sequence" & adjust=="none" & subset=="all"]
  for (label in c("k36me2","k36me3")) {
    m <- earlier[marker==label,estimate]
    value <- mean(held[[paste0("H3K",substring(label,2L))]])
    stopifnot(length(m)==1L,abs(m-value)<1e-8)
    cat(stage,label,"mean held difference",value,"\n")
  }
  print(head(held))
  write_precise(held,file.path(out,paste0("pair_verify_",stage,"_held.tsv")))
}
cat("Verified both selections and saved split results in",out,"\n")
