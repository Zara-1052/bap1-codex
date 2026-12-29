# Compare native 1.2.6 software to the independent 24ng implementation.
# BAP1_CSIF_SOURCE points to the extracted, unmodified public package's
# R source. The SHA-256 requirement below matches the release used in
# the original methods. All transient parser files go to R's tempdir().
# Working directory is research/R
# Rscript verification/chromatin/check_24csif_source.R
library(parallel)
library(data.table)
source("24_normalization/bin_matrices.R")
source("verification/chromatin/compare_tables.R")
source("shared/decimal_input.R")
root <- "24_normalization/tables"
base <- "../reviews/opus_audit/norm_compare"
ref <- file.path(base,"results")
audit <- file.path(base,"verify/results")
read_section <- function(path,chars=character()) {
  d <- fread(path,integer64="double",na.strings=c("NA",""),colClasses=if (length(chars)) list(character=chars) else NULL)
  for (key in names(d)[vapply(d,is.character,TRUE)])
    set(d,i=which(d[[key]]==""),j=key,value=NA_character_)
  d
}

source("24_normalization/spike_free.R")
path <- Sys.getenv("BAP1_CSIF_SOURCE")
stopifnot(file.exists(path),digest::digest(file=path,algo="sha256",serialize=FALSE)==
          "b4790a9ebc1e6c97d15666076d957d383ff303482adc49bd11790032ca1dc0a4")
pkg <- new.env()
sys.source(path,envir=pkg)
choices <- fread(file.path(root,"library_counts.tsv"))
catalog <- list()
# Run the longest count releases first. Use named rows before computing
# the same turning points with the separately loaded source.
for (release in names(suffixes)) {
  roster <- fread(table_file(root,"library_counts",release))
  panels <- unique(roster[mark!="input",.(system,mark)])
  for (i in seq_len(nrow(panels))) {
    kind <- panels$system[i]
    assay <- panels$mark[i]
    id <- paste0(kind,"_",assay,suffixes[[release]])
    panel <- readRDS(matrix_file(root,kind,assay,release))
    grid <- readRDS(bin_file(root,kind))
    k <- grid$kb$rf>=.5
    count <- as.data.frame(panel$kb[k,,drop=FALSE])
    meta <- data.frame(ID=panel$libraries$name,ANTIBODY=assay,GROUP=panel$libraries$genotype)
    rownames(meta) <- meta$ID
    stopifnot(identical(colnames(count),meta$ID))
    prefix <- file.path(tempdir(),id)
    # Recreate the two documented R failures on actual release data.
    if (release=="main" && kind=="esc" && assay=="H2AK119ub") {
      ok <- grid$kb10$rf>=.5
      raw_flags <- ifelse(grid$kb10$peakfree,"True","False")
      first <- tryCatch({ok & raw_flags; "unexpected success"},error=conditionMessage)
      stopifnot(first!="unexpected success")
      cat("Before explicit logical conversion",first,"\n")
      bs <- 1000L
      second <- tryCatch({
        pkg$ParseReadCounts(count,meta,prefix=prefix,binSize=bs,ncores=1)
        "unexpected success"
      },error=conditionMessage)
      cat("Before passing evaluated width",second,"\n")
      stopifnot(grepl("object 'bs' not found",second,fixed=TRUE))
    }
    official <- do.call(pkg$ParseReadCounts,list(data=count,metaFile=meta,prefix=prefix,binSize=1000L,ncores=1L))
    sf <- pkg$CalculateSF(data=official,metaFile=meta)
    shape <- readRDS(file.path(root,"turns",paste0(id,".rds")))
    fresh <- shape$profile
    compared <- all(dim(fresh)==dim(official)) && all(as.matrix(fresh)==as.matrix(official))
    stopifnot(compared)
    difference <- max(abs(as.matrix(official)-as.matrix(fresh)))
    check <- spike_free_factors(fresh)
    stopifnot(difference==0,all(sf$TURNS==check$TURNS),all(sf$SLOPE==check$SLOPE),all(sf$QC==check$QC))
    cat(id,nrow(fresh),"cutoffs, max absolute discrepancy",difference,"\n")
    catalog[[id]] <- data.table(panel=id,library=sf$ID,cutoffs=nrow(fresh),n_regions=nrow(count),
             source_match=compared,max_abs=difference,slope=sf$SLOPE,turns=sf$TURNS,qc=sf$QC)
  }
}
fwrite(rbindlist(catalog),"verification/chromatin/24csif_source.tsv",sep="\t")
cat("All public package matrices and turning points verified\n")

