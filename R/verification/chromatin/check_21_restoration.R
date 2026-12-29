# verification/chromatin/check_21_restoration.R
# Did rebuilding the absent releases change the result of comparing R to them?
# Unit: a complete chromosome release, then a per-field or per-record report.
# Inputs: original digests, earlier field reports and restored_arms/<run>.
# Outputs: release_manifest.tsv, earlier_comparisons.tsv and versions.tsv.
# From research/R, after following 21_variant/REPLAY.md
# Rscript verification/chromatin/check_21_restoration.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("shared/precision.R")
base <- "verification/chromatin"
run <- file.path(base,"restored_arms",Sys.getenv("BAP1_ARM_RUN","run1"))
old <- "../investigations/asymmetry/results"
tables <- "21_variant/tables"
autosomes <- paste0("chr",1:19)
hash <- function(path) digest::digest(file=path,algo="sha256")

# 1. Match the exact source code and the complete Parquets before pooling ----
programs <- fread(file.path(run,"programs.tsv"))
programs[,current := vapply(file.path("..",source),hash,"")]
stopifnot(nrow(programs)==8L,!anyDuplicated(programs$source),all(programs$current==programs$sha256))
releases <- c(arms="manifest.tsv",effects="contrasts_manifest.tsv",grid="grid_sources.tsv")
original <- rbindlist(lapply(releases,function(f) {
  tab <- fread(file.path(old,f))
  if (!"rows" %in% names(tab)) tab[,rows := NA_integer_]
  tab[,.(chrom,rows,size,sha256)]
}),idcol="stage")
receipts <- rbindlist(lapply(c("arms","grid"),function(stage) {
  rbindlist(lapply(autosomes,function(chr)
    fread(file.path(run,paste0("receipt_",stage,"_",chr,".tsv")))))
}))
stopifnot(nrow(receipts)==57L,all(receipts$exact),!anyDuplicated(receipts,by=c("stage","chrom")),
          setequal(receipts$chrom,autosomes),setequal(receipts$stage,names(releases)))
pairs <- merge(original,receipts,by=c("stage","chrom"),all=TRUE,suffixes=c("_then","_now"))
wrong <- pairs[sha256_then!=sha256_now | sha256_then!=expected_sha256 |
                 size!=bytes | size!=expected_bytes | is.na(sha256_then) | is.na(sha256_now)]
if (nrow(wrong)) {
  print(wrong[1])
  stop("Different serialized comparator")
}

# 2. Each check preserves every measured field and exact identity column ----
# 21b includes identity in the reports. 21c and 21h check those columns
# first and then report only measurements. Keep these denominators separate.
prefix <- c(arms="21b_",effects="21c_",grid="21h_grid_")
identity <- c(arms=0L,effects=5L,grid=4L)
summarize_panel <- function(stage,chrom) {
  report <- fread(file.path(run,paste0(prefix[stage],chrom,".tsv")))
  stopifnot(uniqueN(report$n)==1L,!anyDuplicated(report$field))
  difference <- if (stage=="grid") report$unequal else report$different
  data.table(stage=stage,chrom=chrom,n=report$n[1],fields=nrow(report),
             other_keys=unname(identity[stage]),cells=sum(report$n),
             missing=sum(report$missing),missing_changed=sum(report$missing_changed),
             unequal=sum(difference),beyond=sum(report$beyond),
             sign_changes=sum(report$sign_changes),max_abs_error=max(report$max_error))
}
panels <- rbindlist(lapply(names(prefix),function(stage)
  rbindlist(lapply(autosomes,function(chr) summarize_panel(stage,chr)))))
manifest <- merge(panels,pairs,by=c("stage","chrom"),all=TRUE)
stopifnot(nrow(manifest)==57L,all(manifest$beyond==0),all(manifest$missing_changed==0),
          all(manifest[!is.na(rows),rows==n]))
grid <- fread(file.path(tables,"grid_n.tsv"))[,.(eligible=sum(eligible)),by=chrom]
grid_n <- merge(grid,manifest[stage=="grid"],by="chrom",all=TRUE)
support <- fread(file.path(tables,"support.tsv"))
stopifnot(nrow(grid_n)==19L,all(grid_n$eligible==grid_n$n),
          sum(support$eligible)==manifest[stage=="effects",sum(n)])
write_precise(manifest,file.path(run,"release_manifest.tsv"))
print(manifest[,.(chromosomes=.N,bytes=sum(as.double(bytes)),rows=sum(n),fields=unique(fields),
                 cells=sum(cells),missing=sum(missing),unequal=sum(unequal),
                 signs=sum(sign_changes),maximum=max(max_abs_error)),by=stage])

# 3. Require byte agreement with the complete pre-retirement check series ----
# The evidence includes every discrepancy record and every weight panel.
earlier <- list.files(file.path(base,"fields"),pattern="^21[bceh]_.*[.]tsv$")
earlier <- setdiff(earlier,c("21b_connected.tsv","21h_rna_bin_counts.tsv","21h_rna_bin_libraries.tsv"))
earlier <- earlier[!grepl("^21h_initial_",earlier)]
files <- c(file.path("fields",earlier),"21c_records.tsv","21e_separation.tsv")
names_now <- list.files(run,pattern="^21[bceh]_.*[.]tsv$")
stopifnot(setequal(names_now,basename(files)),length(files)==173L)
comparison <- data.table(prior=files,reconstructed=basename(files))
comparison[,prior_sha256 := vapply(file.path(base,prior),hash,"")]
comparison[,current_sha256 := vapply(file.path(run,reconstructed),hash,"")]
comparison[,same := prior_sha256==current_sha256]
fwrite(comparison,file.path(run,"earlier_comparisons.tsv"),sep="\t")
cat(sum(comparison$same),"of",nrow(comparison),"original reports byte identical\n")
if (any(!comparison$same)) {
  print(comparison[!same][1])
  stop("Inspect the first changed report")
}
weights <- rbindlist(lapply(grep("^21e_weights_",names_now,value=TRUE),function(f) {
  d <- fread(file.path(run,f))
  data.table(file=f,n=unique(d$n),orientations=d[field=="orientation",n],
             weights=sum(d[!field %in% c("id","orientation"),n]),
             max_error=max(d$max_abs_error),errors=sum(d$beyond+d$crossings+d$missing_changed))
}))
stopifnot(nrow(weights)==48L,all(weights$errors==0),all(weights$n==weights$orientations))
write_precise(weights,file.path(run,"weight_panels.tsv"))
print(weights[,.(panels=.N,records=sum(n),individual_weights=sum(weights),maximum=max(max_error))])

# 4. Record the R and Python libraries used by the isolated replay ----
r_packages <- c("data.table","reticulate","digest")
py_packages <- c("pandas","pyarrow","h5py","numpy","scipy","sklearn")
versions <- c(R=R.version.string,setNames(vapply(r_packages,function(p)
  as.character(packageVersion(p)),""),r_packages),
  python=reticulate::py_config()$version_string,
  setNames(vapply(py_packages,function(p) reticulate::py_get_attr(
    reticulate::import(p),"__version__") |> reticulate::py_to_r() |> as.character(),""),py_packages))
fwrite(data.table(name=names(versions),version=unname(versions)),file.path(run,"versions.tsv"),sep="\t")
print(versions)
