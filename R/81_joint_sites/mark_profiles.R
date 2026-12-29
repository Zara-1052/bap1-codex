# 81_joint_sites/mark_profiles.R
# A raw count is normalized per million readable fragments in its
# own library. An input already on the mean track scale stays there.
source("81_joint_sites/descriptive_profiles.R")
band_libraries <- function() read.delim(file.path(joint_tables,"band_libraries.tsv"))
selected_mass <- function(a) {
  # Give each date split 1/36 of each arm. Then add contributions
  # at peaks selected in more than one split. Never include up/up.
  keep <- a$codes$group %in% response_classes[1:4]
  codes <- a$codes[keep, ]
  groups <- sort(unique(codes$group),method="radix")
  stopifnot(all(table(codes$group)==36L))
  w <- vapply(groups,function(group) {
    use <- which(keep & a$codes$group==group)
    drop(as.matrix(a$incidence[,use,drop=FALSE]%*%(1/(36*a$codes$n[use]))))
  },numeric(nrow(a$incidence)))
  rows <- which(rowSums(w)>0)
  w <- w[rows, ,drop=FALSE]
  rownames(w) <- rows-1L
  stopifnot(max(abs(colSums(w)-1))<1e-9)
  w
}
matched_mass <- function(w,ok,mask) {
  selected <- w[ok[[mask]][match(w$row,ok$row)], ]
  key <- paste(selected$assignment,selected$group)
  total <- ave(selected$weight,key,FUN=sum)
  kept <- selected$weight/total/8
  rows <- sort(unique(selected$row))
  groups <- sort(unique(selected$group),method="radix")
  result <- matrix(0,length(rows),length(groups),dimnames=list(as.character(rows),groups))
  for (group in groups) {
    i <- selected$group==group
    y <- rowsum(kept[i],selected$row[i])
    result[rownames(y),group] <- y[,1]
  }
  stopifnot(max(abs(colSums(result)-1))<1e-9)
  result
}
# Aggregate first over peaks, then over like libraries. Take the
# log ratio within each collection. No pseudocount enters this ratio.
pool_marks <- function(signals,w,meta) {
  j <- match(as.integer(rownames(w)),signals$row)
  chosen <- meta[meta$main, ]
  z <- as.matrix(signals[j,chosen$name])
  raw <- which(chosen$kind=="count")
  z[,raw] <- sweep(z[,raw],2,1e6/chosen$lib[raw],"*")
  library <- crossprod(z,w)
  stopifnot(!anyNA(j),all(library>0))
  panels <- unique(chosen[c("arm","collection")])
  rows <- lapply(seq_len(nrow(panels)),function(i) {
    a <- panels$arm[i]
    b <- panels$collection[i]
    use <- chosen$arm==a & chosen$collection==b
    ctrl <- colMeans(library[use & chosen$gt=="ctrl", ,drop=FALSE])
    mut <- colMeans(library[use & chosen$gt=="mut", ,drop=FALSE])
    data.frame(assay=a,collection=b,group=colnames(w),ctrl,mut,effect=log2(mut/ctrl),row.names=NULL)
  })
  dplyr::bind_rows(rows)
}
# Keep the split-specific groups for evaluation on the dates not
# selected. The combined mass over splits cannot reproduce these values.
held_profiles <- function(signals,meta,mark,dates,member) {
  m <- meta[meta$stage=="adult" & meta$mark==mark, ]
  cpm <- sweep(as.matrix(signals[m$name]),2,m$lib,"/")*1e6
  batches <- sort(unique(m$collection))
  held <- lapply(dates[[paste0(mark,"_sel")]],function(s) setdiff(batches,strsplit(s,"|",fixed=TRUE)[[1]]))
  keep <- member$codes$group %in% response_classes[1:4]
  codes <- member$codes[keep, ]
  weights <- member$incidence[,keep,drop=FALSE]
  change <- vapply(batches,function(batch) {
    measured <- function(gt) {
      columns <- which(m$collection==batch & m$gt==gt)
      stopifnot(length(columns)>0)
      level <- rowMeans(cpm[,columns,drop=FALSE])
      drop(as.matrix(Matrix::crossprod(weights,level)))/codes$n
    }
    ratio <- measured("mut")/measured("ctrl")
    log2(ratio)
  },numeric(nrow(codes)))
  list_of_dates <- held[match(codes$split,dates$split)]
  test <- vapply(seq_len(nrow(codes)),function(i) mean(change[i,list_of_dates[[i]]]),0.0)
  stopifnot(all(is.finite(test)))
  data.frame(codes[c("split","spec","mask","group")],assay=mark,effect=test)
}
