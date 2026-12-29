source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
# Read 894 fresh source likelihood inputs in split order. Compare
# each actual site identity, boolean assignment, full fitted weight,
# design column order and three column moments. The 1e-10 weight
# and 2e-11 + 1e-12 relative moment bounds allow differences from
# glm.fit stopping and accumulation order, with exact arm decisions.
source("29_k36/peak_measures.R")
folder <- Sys.getenv("BAP1_K36_REPLAY")
if (!nzchar(folder)) stop("Run replay_29k13.py first with BAP1_K36_REPLAY set")
records <- record(folder,"comparisons.tsv")
measurements <- as.data.table(read_panel("ub","local"))
# Reuse the two executed biological designs without launching either
# section or reading the archived assignment weights into the analysis.
for (filename in c("29_k36/section_29k13_independent_replicates.R","29_k36/section_29k16_counts_at_summits.R")) {
  for (expr in parse(filename)) {
    if (is.call(expr) && identical(expr[[1L]],as.name("<-")) &&
        as.character(expr[[2L]]) %in% c("split_sites","site_measures","scale_design"))
      eval(expr)
  }
}
checks <- list()
for (use in c("training","holdout","all")) {
  d <- matching_population(use)
  locations <- record(folder,paste0(use,".tsv"))
  stopifnot(identical(d$landmark,locations$landmark))
  assays <- k36_panels(d)
  x <- site_measures(d)
  scales <- readRDS(file.path(scale_root,paste0("k36scale_",use,"_assignments.rds")))
  first <- setNames(lapply(k36_marks,function(tag)
     readRDS(file.path(split_root,paste0("k36_",use,"_",tag,"_assignments.rds")))),k36_marks)
  for (i in which(records$scope==use)) {
    row <- records[i]
    if (row$run>=0L) {
      fit <- first[[row$score]]
      j <- row$run+1L
      ix <- which(names(fit$arms)==row$mode)[j]
      w <- fit$arms[[ix]]
      if (row$mode=="loc") q <- split_sites(d,assays,row$score,fit$splits[[j]])$d
      stopifnot(identical(q$landmark,fit$landmark[w$index]))
      design <- split_design(q,row$mode)
    } else {
      w <- scales[score==row$score & mode==row$mode]
      q <- x[w$index]
      other <- setdiff(k36_marks,w$mark[1L])
      q[,other_baseline:=get(paste0(other,"_c"))]
      design <- scale_design(q,row$mode)
      stopifnot(identical(q$landmark,w$landmark))
    }
    stopifnot(nrow(w)==row$n,nrow(design)==row$n,identical(row$fields,paste(colnames(design),collapse=",")))
    n <- nrow(w)
    expected <- 4L*n+3L*ncol(design)
    z <- readBin(file.path(folder,paste0(row$index,".bin")),"double",n=expected+1L,endian="little")
    stopifnot(length(z)==expected)
    a <- matrix(z[seq_len(4L*n)],ncol=4L)
    if (any(w$index!=a[,1L] | w$upper!=a[,2L])) stop("Different assignment at replay ",row$index)
    if (any((w$w_high>0)!=(a[,3L]>0) | (w$w_low>0)!=(a[,4L]>0)))
      stop("Different positive weight at replay ",row$index)
    stopifnot(is.na(row$reason)==any(w$w_high>0))
    moments <- c(colMeans(design),colMeans(design^2),colMeans(design*seq(0,1,length.out=n)))
    y <- z[-seq_len(4L*n)]
    delta <- abs(moments-y)
    weight_gap <- abs(as.matrix(w[,.(w_high,w_low)])-a[,3:4])
    largest <- which.max(weight_gap)
    err <- cbind(row[,.(scope,score,mode,run,n,reason)],
          data.table(columns=ncol(design),moment_gap=max(delta),weight_gap=max(weight_gap),
                     landmark=q$landmark[(largest-1L)%%n+1L]))
    if (any(delta>2e-11+1e-12*abs(y)) || max(weight_gap)>1e-10) {
      print(err)
      stop("Different inputs or weights for ",row$index)
    }
    checks[[i]] <- err
  }
}
audit <- rbindlist(checks)
print(audit[,.(selections=sum(n),fits=.N,failed=sum(!is.na(reason)),max_weight=max(weight_gap),
              max_moment=max(moment_gap)),by=.(scope,split=run>=0L)])
write_precise(audit,"verification/chromatin/fields/29k13_replay.tsv")
