# verification/rna/check_69gd12.R
# Rscript verification/rna/check_69gd12.R from research/R in mariner_env
# All IDs exact. Coefficients allow 1e-9 for weighted matrix and centering
# reductions. Intervals allow 1e-8, below the original direct check of 1e-7.
source("shared/formats.R")
source("shared/precision.R")
root <- "69_granule_dna/tables"
archive <- "../investigations/granule_dna/results"
proof <- "verification/rna"
models <- Sys.getenv("GRANULE_MODELS_REPLAY",file.path(proof,"iterations/granule/models"))
keys <- function(d,fields) do.call(paste,c(d[fields],sep=" "))
match_rows <- function(a,b,fields) {
  x <- keys(a,fields)
  y <- keys(b,fields)
  stopifnot(!anyDuplicated(x),!anyDuplicated(y),setequal(x,y))
  match(x,y)
}
records <- list()
for (phase in c("first_three","first_six","all")) {
  folder <- file.path(root,phase)
  replay <- file.path(models,phase)
  old <- if (phase=="first_six") replay else file.path(archive,phase)
  a <- read.delim(file.path(folder,"neighbors_support.tsv"))
  b <- read.delim(file.path(old,"neighbors_support.tsv"))
  c <- read.delim(file.path(replay,"neighbor_members.tsv.gz"))
  tags <- c("rule","group","split")
  j <- match_rows(a,b,tags)
  stopifnot(all(a$n==b$n[j]),all(a$tiles==b$tiles[j]),all(a$support==as.logical(b$support[j])),
            identical(a$ordered_sha,c$ordered_sha[match_rows(a,c,tags)]))
  values <- read.delim(file.path(folder,"neighbors.tsv.gz"))
  ref <- read.delim(file.path(old,"neighbors.tsv.gz"))
  keys_stat <- c("rule","group","method","term","endpoint")
  ref <- ref[match_rows(values,ref,keys_stat),]
  fields <- c("value","lo","hi","screen11","screen12","screen21","screen22")
  errors <- abs(as.matrix(values[fields])-as.matrix(ref[fields]))
  tolerance <- c(1e-9,1e-8,1e-8,rep(1e-9,4))
  stopifnot(all(sweep(errors,2,tolerance,"<=")))
  sign_changes <- sum(sign(values$value)!=sign(ref$value))
  classifications <- sum((values$lo>0)!=(ref$lo>0) | (values$hi<0)!=(ref$hi<0))
  fits <- readRDS(file.path(folder,"neighbors_deletions.rds"))
  source_rows <- read.delim(file.path(replay,"neighbor_keys.tsv.gz"))
  original <- read_npz(file.path(replay,"neighbor_jackknife.npz"))$omissions
  assembled <- list()
  for (rule in names(fits)) for (group in names(fits[[rule]])) {
    parts <- fits[[rule]][[group]]
    for (s in names(parts)) {
      fit <- parts[[s]]
      term <- do.call(rbind,strsplit(dimnames(fit)[[1]]," ",fixed=TRUE))
      id <- data.frame(rule,group,split=s,method=term[,1],term=term[,2])
      labels <- data.frame(id[rep(seq_len(nrow(id)),dim(fit)[2]),],
                           endpoint=rep(dimnames(fit)[[2]],each=dim(fit)[1]))
      assembled[[length(assembled)+1L]] <- data.frame(labels,matrix(fit,ncol=20L))
    }
  }
  raw <- do.call(rbind,assembled)
  idx <- match_rows(raw,source_rows,c(keys_stat,"split"))
  differences <- abs(as.matrix(raw[paste0("X",1:20)])-original[idx,])
  stopifnot(max(differences)<1e-9)
  i <- which(differences==max(differences),arr.ind=TRUE)[1,]
  records[[phase]] <- data.frame(phase,archived=phase!="first_six",rules=nrow(a),
    unsupported=sum(!a$support),rows=nrow(values),max_points=max(errors[,"value"]),
    max_screen=max(errors[,4:7]),max_interval=max(errors[,2:3]),sign_changes,classifications,
    deletion_cells=length(differences),max_deletion=max(differences),
    worst_omission=i[2]-1L,worst=keys(raw[i[1],],c(keys_stat,"split")))
}
result <- do.call(rbind,records)
print(result)
write_precise(result,file.path(proof,"69gd12.tsv"))
