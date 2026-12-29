# Validation only. Match the retained regional datasets and numerical
# traces in their native row order, with case-insensitive Boolean spelling.
source("verification/rna/panel_checks.R")
source("shared/precision.R")
source("shared/formats.R")
image_data <- "29_takei/tables"
transfer <- file.path(image_data,"transfer")
image_archive <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/takei")
takei_replay <- "verification/rna/iterations/29_takei"
id_hash <- function(x) digest::digest(writeBin(as.integer(x),raw(),size=4L,endian="little"),
                                      algo="sha256",serialize=FALSE)
digest_file <- function(x) digest::digest(file=x,algo="sha256")
takei_table <- function(label,atol=1e-12,rtol=1e-11,signed=c("rho","r","effect","estimate","delta",
       "low","high","chr_low","chr_high","interaction","adult","adult_low","adult_high","early",
       "early_low","early_high","adult_chr_low","adult_chr_high","early_chr_low","early_chr_high"),
       keys=NULL,folder=transfer,archive=panel_source) {
  name <- paste0("takei_",label)
  panel_check(name,folder,archive,key=keys,atol=atol,rtol=rtol,signed=signed)
}
check_multinomial <- function(matrix,folder,seed) {
  name <- paste0("draws_",seed,"_",ncol(matrix),"_",nrow(matrix),".npz")
  original <- read_npz(file.path(takei_replay,folder,name))$w
  stopifnot(identical(dim(matrix),dim(original)))
  data.table(panel=folder,seed=seed,n=nrow(matrix),k=ncol(matrix),changed=sum(matrix!=original),
             digest=id_hash(t(matrix)))
}

# Compare each attempted match, including failures. The matrix contains
# continuous columns, squares and chromosome indicators. Require exact
# outcomes and indicator values, 1e-12 absolute and relative on the rest.
check_site_design <- function(x,y,branch,i) {
  file <- file.path(takei_replay,branch,sprintf("design_%03d.npz",i))
  a <- read_npz(file)
  stopifnot(nrow(x)==length(a$y),all(y==a$y),length(x)==length(a$x))
  largest <- 0
  outside <- 0L
  if (ncol(x)>0L) {
    stopifnot(identical(dim(a$x),dim(x)),identical(as.character(a$fields),colnames(x)))
    diff <- abs(x-a$x)
    bound <- 1e-12+1e-12*abs(a$x)
    constant <- vapply(seq_len(ncol(x)),function(j)all(a$x[,j] %in% 0:1),TRUE)
    bound[,constant] <- 0
    largest <- max(diff)
    outside <- sum(diff>bound)
  }
  data.table(branch=branch,index=i,n=nrow(x),case=sum(y),features=ncol(x),
             largest=largest,outside=outside)
}
