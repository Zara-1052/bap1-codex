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
# Independent check on the exploratory omission of H2A.Z change
# from its own adjustment. Use the input matrices restored from
# the source in replay_29g.py. Use SVD projections and explicitly
# sum cross-products for distinct pairs. Keep the 29g06 bounds.
source("29_gene_links/local_regression.R")
out <- link_root
scratch <- Sys.getenv("BAP1_GENELINK_REPLAY")
if (!nzchar(scratch)) stop("Run replay_29g.py first in a fresh BAP1_GENELINK_REPLAY")
m <- record(scratch,"scales.tsv")[mode=="extended"]
estimate <- function(X,y,pairs) {
  n <- dim(pairs)[1L]
  r <- dim(pairs)[2L]
  basis <- svd(X,nv=0L)$u
  resid <- function(x)x-basis%*%crossprod(basis,x)
  assay <- lapply(seq_len(r),function(i)resid(pairs[,i,]))
  midpoint <- Reduce("+",assay)/r
  numerator <- crossprod(midpoint,resid(y))
  independent <- matrix(0,2L,2L)
  for (i in seq_len(r)) for (j in setdiff(seq_len(r),i))
    independent <- independent+crossprod(assay[[i]],assay[[j]])
  independent <- independent/(r*(r-1L))
  raw <- solve(crossprod(midpoint),numerator)
  adjusted <- solve(independent,numerator)
  c(raw,raw[1]-raw[2],adjusted,adjusted[1]-adjusted[2])
}
tests <- list()
for (scope in c("training","holdout","all")) {
  scope_name <- scope
  prefix <- paste0("scales_",scope)
  observed <- new(paste0(prefix,".tsv"))
  marked <- new(file.path("extension",paste0(prefix,"_identified.tsv")))
  affected <- observed$target=="z_d" & observed$mode=="extended"
  stopifnot(identical(affected,!marked$identifiable),
       identical(as.data.frame(observed[!affected]),as.data.frame(marked[!affected,!"identifiable"])),
       all(is.na(marked$slope[affected])),all(is.na(marked$hi[affected])),all(is.na(marked$lo[affected])))
  data <- readRDS(file.path(out,paste0(prefix,"_populations.rds")))
  estimates <- readRDS(file.path(out,"extension",paste0(prefix,"_refits.rds")))
  rows <- m[which(m$scope==scope_name)]
  for (i in seq_len(nrow(rows))) {
    entry <- rows[i]
    d <- data[[entry$definition]]
    original <- read_npz(file.path(scratch,paste0(entry$index,".npz")))
    cols <- colnames(context_design(d,"extended",entry$definition))
    X <- original$design[,cols!="z_d",drop=FALSE]
    outcome <- original$outcomes[,match("z_d",strsplit(entry$targets,",",fixed=TRUE)[[1]])]
    stopifnot(length(outcome)==nrow(d),all(outcome==d$z_d))
    fit <- estimates[[entry$definition]][[entry$mark]]
    labels <- strsplit(entry$omissions,",",fixed=TRUE)[[1L]]
    expected <- vapply(labels,function(chr) {
      use <- d$chrom!=chr
      estimate(X[use,,drop=FALSE],outcome[use],original$library[use,,,drop=FALSE])
    },numeric(6))
    actual <- cbind(fit$full$slopes[,1L],t(fit$leave[,,1L]))
    stopifnot(all(abs(actual-expected)<=5e-10+5e-11*abs(expected)),all(sign(actual)==sign(expected)))
    k <- length(labels)-1L
    se <- apply(expected[,-1L],1L,sd)*(k-1L)/sqrt(k)
    half <- qt(.975,k-1L)*se
    stopifnot(max(abs(fit$rows$lo-expected[,1]+half))<5e-10,
              max(abs(fit$rows$hi-expected[,1]-half))<5e-10)
    tests[[length(tests)+1L]] <- data.table(scope=entry$scope,definition=entry$definition,
        mark=entry$mark,n=nrow(d),fits=ncol(expected),max_gap=max(abs(actual-expected)),
        max_se_gap=max(abs(fit$rows$se-se)),intervals_excluding_zero=sum(fit$rows$lo*fit$rows$hi>0))
  }
}
checks <- rbindlist(tests)
print(checks[,.(fits=sum(fits),max_gap=max(max_gap),max_se_gap=max(max_se_gap),
          intervals_excluding_zero=sum(intervals_excluding_zero)),by=scope])
write_precise(checks,"verification/chromatin/fields/29g07_crossproducts.tsv")
