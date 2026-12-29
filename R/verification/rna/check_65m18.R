# From research/R   Rscript verification/rna/check_65m18.R
source("verification/rna/meth_context_checks.R")
prior <- read_npz(file.path(capture4,"analysis/graph.npz"))
bars <- read4("plot_calls.tsv")
lines <- read4("plot_information.tsv")
points <- read4("plot_pca.tsv")
splits <- read4("plot_splits.tsv")
labels <- read4("plot_split_labels.tsv")
checks <- list()
for (j in 0:1) {
  x <- bars[bars$mark==marks[j+1],]
  for (i in seq_len(nrow(x))) {
    key <- paste0("bar_",j,"_",i-1L)
    checks[[key]] <- part4(key,c(x$x[i]-.12,x$width[i],x$percent[i]),prior[[key]],tol=1e-12)
  }
  scores <- points[points$subset==unique(points$subset)[j+1L],]
  for (i in 1:8) {
    key <- paste0("dot_",j+3L,"_",i-1L)
    checks[[key]] <- part4(key,c(scores$x[i],scores$y[i]),as.vector(prior[[key]]))
  }
  cls <- c("auto","X")[j+1L]
  z <- splits[splits$cls==cls,]
  field <- paste0("dot_5_",4*j)
  checks[[field]] <- part4(field,as.matrix(z[c("x","relative")]),prior[[field]],tol=1e-12)
  for (k in 1:3) {
    key <- paste0("dot_5_",4*j+k)
    named <- labels[labels$cls==cls & labels$label==c("G","S","B")[k],]
    checks[[key]] <- part4(key,c(named$x,named$relative),as.vector(prior[[key]]),tol=1e-12)
  }
}
for (j in 1:4) {
  key <- paste0("line_2_",j-1L)
  d <- lines[lines$context==contexts[j],]
  checks[[key]] <- part4(key,as.matrix(d[c("x","angular")]),prior[[key]],tol=1e-12)
}
stopifnot(length(checks)==64L,all(labels$rank_ms %in% 1:35))
save4(checks,"18")
