# Rscript verification/external/check_56h.R
source("56_direction/paired_counts.R")
source("verification/core/compare.R")
panel <- paired_panel()
work <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/direction")
reference <- "../investigations/direction/results"
roster <- read_tsv(file.path(direction_tables,"paired_manifest.tsv"))
report <- list()
# Every panel index, original count, measurement after single-precision
# conversion and missing call is an exact comparison. Use the archived
# selected row indices to look up unaggregated counts by library.
check <- function(a,b,name,group) {
  stopifnot(length(a)==length(b),identical(dim(a),dim(b)))
  fail <- which(xor(is.na(a),is.na(b)) | (!is.na(a) & !is.na(b) & a!=b))
  if (length(fail)) stop(name," ",group," mismatch at ",fail[1])
  data.frame(field=name,group,n=length(a),missing=sum(is.na(a)),failed=length(fail))
}
index <- list()
nano <- paired_calls("nano")
for (k in 1:19) {
  chr <- autosomes[k]
  target <- read_npz(file.path(work,"selected",paste0(chr,".npz")))
  i <- which(panel$chrom==k)
  index[[chr]] <- target$grid+1L
  for (name in names(panel)) {
    x <- panel[[name]]
    sub <- switch(as.character(length(dim(x))),"0"=x[i],"2"=x[i,],"3"=x[i,,])
    report[[length(report)+1L]] <- check(sub,target[[name]],name,chr)
  }
  stopifnot(all(target$labels==colnames(panel$masks)))
  raw <- target$nano
  for (j in 1:2) {
    a <- raw[,2*j-1,,]+raw[,2*j,,]
    for (field in names(nano)) {
      value <- switch(field,H=a[,,1],M=a[,,2],T=a[,,1]+a[,,2],n=a[,,1]+a[,,2]+a[,,3])
      report[[length(report)+1L]] <- check(nano[[field]][i,j,],value,paste0("CBM",j+1,"_",field),chr)
    }
  }
}
for (name in c("pilot","WGBS","TAB","Li39")) {
  counts <- paired_calls(name)
  rows <- roster[roster$stage==name,]
  panel_ids <- if (name=="Li39") read_tsv(file.path(reference,"files_li_P39.tsv"))$gsm else
      read_tsv(file.path(reference,paste0("files_",name,".tsv")))$sample
  stopifnot(identical(rows$sample,panel_ids))
  for (j in 1:4) {
    libraries <- rows$sample[rows$column==j]
    prior <- array(0,c(length(panel$pos),2,2))
    stopifnot(length(libraries)==if (name=="TAB") 2 else 1)
    for (sample in libraries) {
      folder <- if (name=="Li39") file.path(work,"Li") else work
      raw <- read_npz(file.path(folder,paste0(sample,".npz")),autosomes)
      for (k in 1:19) {
        i <- which(panel$chrom==k)
        prior[i,,] <- prior[i,,]+raw[[k]][index[[k]],,]
      }
    }
    report[[length(report)+1L]] <- check(counts[,j,,],prior,name,paste(libraries,collapse=","))
    cat(name,libraries,"exact\n")
  }
}
d <- do.call(rbind,report)
print(aggregate(cbind(n,missing,failed)~field,d,sum))
write_precise(d,"verification/external/56h.tsv")
