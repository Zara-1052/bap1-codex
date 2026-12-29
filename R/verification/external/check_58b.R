# Rscript verification/external/check_58b.R
# Compare two real test stores, both negative tests and a full synthetic
# transfer with known split counts. No synthetic data are used in 58c.
source("verification/core/compare.R")
source("58_evoc/zarr_counts.R")
replay <- "verification/external/iterations/58"
test <- list()
for (label in c("plasmid","example")) {
  y <- readRDS(file.path(evoc_tables,paste0(label,".rds")))
  x <- read_npz(file.path(replay,paste0(label,".npz")),c("counts","pos"))
  stopifnot(identical(dim(x$counts),dim(y$counts)),all(y$panel$pos0==x$pos),all(y$counts==x$counts))
  test[[label]] <- data.frame(store=label,rows=nrow(y$panel),fields=length(x$counts),mismatches=sum(y$counts!=x$counts))
}
plasmid <- list.files(file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),
    "mariner_hi-c/biomodal/upstream/duet-1.5.0_evoC_Bap1_run_6bp/controls/zarr_store"),
    pattern="[.]zarrz$",full.names=TRUE)
changed <- readRDS(file.path(evoc_tables,"plasmid.rds"))
p <- changed$panel
p$pos0[nrow(p)] <- p$pos0[nrow(p)]+1L
reject <- function(expr,message) {
  seen <- tryCatch({force(expr);"accepted"},error=function(e) conditionMessage(e))
  cat(seen,"\n")
  stopifnot(startsWith(seen,message))
}
reject(scan_strands(plasmid,p,changed$header$samples,changed$header),"2 missing")
reject(list_source(plasmid,"wrong"),"Sample set differs")

# Reverse rows and samples using the same NumPy generator and C draw
# order as the original technical fixture. Partition mutually exclusive
# counts before restoring the total modified and total observed margins.
panel <- evoc_panel()
merged <- readRDS(file.path(evoc_request,"merged.rds"))
spec <- jsonlite::read_json(file.path(evoc_request,"spec.json"))
root <- tempfile("checks_58b_",tmpdir=Sys.getenv("TMPDIR",tempdir()))
dir.create(root,recursive=TRUE)
cat("Private test directory",root,"\n")
make_test_store <- function(path,job,seed) {
  genome <- unlist(job$samples)
  n <- nrow(panel)
  rng <- np$random$default_rng(as.integer(seed))
  disjoint <- y <- merged[,genome, ]
  disjoint[, ,5] <- y[, ,5]-y[, ,3]-y[, ,4]
  disjoint[, ,3] <- y[, ,3]-y[, ,1]-y[, ,2]
  stopifnot(min(disjoint)>=0)
  forward <- array_from_file(rng$binomial(np$ascontiguousarray(disjoint,dtype="int64"),.45))
  dimnames(forward) <- dimnames(y)
  forward[, ,3] <- forward[, ,3]+forward[, ,1]+forward[, ,2]
  forward[, ,5] <- forward[, ,5]+forward[, ,3]+forward[, ,4]
  order <- array_from_file(rng$permutation(8L))+1L
  swap <- array_from_file(rng$random(as.integer(n)))<.55
  row <- seq_len(2L*n)
  row[rep(swap,each=2)] <- as.vector(rbind(2L*which(swap),2L*which(swap)-1L))
  site <- (row+1L)%/%2L
  reverse <- (row-1L)%%2L
  basis <- as.integer(seed%%2L)
  chrom <- if (basis) panel$chrom else sub("^chr","",panel$chrom)
  store <- zarr$ZipStore(path,mode="w")
  on.exit(store$close())
  a <- zarr$group(store=store)$create_group("arrays")
  a$attrs$update(reticulate::dict(context="CG",coordinate_basis=basis,ref_name="test only"))
  a$array("sample_id",np$array(genome[order],dtype="U"))
  chunk <- reticulate::tuple(8129L)
  a$array("strand",np$array(c("+","-")[reverse+1L],dtype="U"),chunks=chunk)
  a$array("ref_position",np$array(panel$pos0[site]+reverse+basis,dtype="<u4"),chunks=chunk)
  a$array("contig",np$array(chrom[site],dtype="<U5"),chunks=chunk)
  for (j in seq_along(evoc_fields)) {
    values <- forward[site,order,j]
    use <- reverse==1L
    values[use, ] <- y[site[use],order,j]-values[use, ]
    a$array(evoc_fields[j],np$array(values,dtype="<u4"),chunks=reticulate::tuple(8129L,8L))
  }
  forward
}
stores <- controls <- list()
for (i in 1:2) {
  request <- spec$datasets[[i]]
  label <- request$stage
  stores[[label]] <- file.path(root,paste0(label,".zarrz"))
  controls[[label]] <- make_test_store(stores[[label]],request,1207L+i)
  print(list_source(stores[[label]],unlist(request$samples)))
}
file <- file.path(root,"fixture.zip")
stopifnot(!file.exists(file))
manifest <- write_strands(stores,spec,panel,file)
before <- digest::digest(file=file,algo="sha256")
reject(write_strands(stores,spec,panel,file),"Choose a fresh destination")
stopifnot(before==digest::digest(file=file,algo="sha256"),nrow(unzip(file,list=TRUE))==17L)
evidence <- list()
for (data in manifest$datasets) {
  stage <- data$stage
  reference <- read_tsv(file.path(replay,paste0(stage,".tsv")))
  actual <- do.call(rbind,lapply(data$records,function(record) {
    id <- record$sample
    x <- evoc_counts(file,id,nrow(panel),record$merged_sha256)
    truth <- controls[[stage]][,id, ]
    stopifnot(all(x[,1, ]==truth),all(x[,2, ]==merged[,id, ]-truth))
    data.frame(sample=id,sha256=record$sha256,paired=record$paired)
  }))
  evidence[[stage]] <- compare_tables(actual,reference,stage)
}
write_precise(do.call(rbind,test),"verification/external/58b_real.tsv")
save_comparison(do.call(rbind,evidence),"verification/external/58b.tsv")
