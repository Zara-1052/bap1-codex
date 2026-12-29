# Rscript verification/chromatin/check_21h.R from research/R
# Check every adjacent pair and retained effect. Integer eligibility and
# all keys are exact. Continuous outputs allow two float32 units at 1
# plus two relative units as in 21c. This covers reductions on wider
# groups of tiles, logs and the explicitly single-precision archive.
source("verification/chromatin/compare_tables.R")
source("shared/formats.R")
source("21_variant/arm_effects.R")
source("21_variant/grid_windows.R")
source("verification/chromatin/arm_reference.R")
arm_dir <- Sys.getenv("BAP1_ARM_DIR",file.path(Sys.getenv("TMPDIR",tempdir()),"bap1_arms"))
out <- "21_variant/tables"
ref <- "../investigations/asymmetry/results"
focus <- Sys.getenv("BAP1_GRID_CHROM")
chromosomes <- if (nzchar(focus)) strsplit(focus,",",fixed=TRUE)[[1L]] else chromosomes_mm10
for (chr in chromosomes) {
  files <- grid_file(arm_dir,chr,grid_widths)
  x <- rbindlist(lapply(files,readRDS),fill=TRUE)
  x <- select_split(x)
  y <- reference_panel(chr,"grid")
  stopifnot(nrow(x) == nrow(y),setequal(names(x),names(y)),!anyDuplicated(x,by=c("arm_kb","start")))
  for (key in c("arm_kb","chrom","start","end")) stopifnot(all(x[[key]]==y[[key]]))
  old <- fread(file.path(ref,"grid_n.tsv"))[chrom == chr]
  compare_arms(paste0("21h_support_",chr),file.path(out,"grid",paste0(chr,"_counts.tsv.gz")),
                 old,c("chrom","arm_kb"))
  affected <- list()
  checks <- rbindlist(lapply(setdiff(names(x),c("arm_kb","chrom","start","end")),function(field) {
    a <- x[[field]]
    b <- y[[field]]
    mismatch <- xor(is.na(a),is.na(b))
    valid <- !is.na(a) & !is.na(b)
    tol <- if (grepl("^(nref|ncg)_|^share_ok$|^pc_complete$",field)) 0 else 2*2^(-23)
    error <- abs(a-b)
    mismatch[valid] <- error[valid] > tol * (1+abs(b[valid]))
    unequal <- which((valid & a != b) | mismatch)
    if (length(unequal)) {
      affected[[field]] <<- data.table(chrom=chr,start=x$start[unequal],arm_kb=x$arm_kb[unequal],
                                      field=field,calculated=a[unequal],archived=b[unequal],
                                      difference=a[unequal]-b[unequal],
                                      sign_change=sign(a[unequal])!=sign(b[unequal]))
    }
    if (any(mismatch)) {
      bad <- which(mismatch)[1]
      print(x[bad,c("chrom","start","arm_kb",field),with=FALSE])
      print(y[bad,c("chrom","start","arm_kb",field)])
    }
    data.table(field,n=length(a),missing=sum(!valid),missing_changed=sum(xor(is.na(a),is.na(b))),
               unequal=sum(error[valid]>0),beyond=sum(mismatch),atol_rtol=tol,
               max_error=max(c(0,error[valid])),sign_changes=sum(sign(a[valid])!=sign(b[valid])))
  }))
  fwrite(checks,file.path(arm_proof,paste0("21h_grid_",chr,".tsv")),sep="\t")
  if (length(affected)) fwrite(rbindlist(affected),
       file.path(arm_proof,paste0("21h_records_",chr,".tsv")),sep="\t")
  cat(chr, nrow(x), "pairs,",sum(checks$unequal),"unequal values,",sum(checks$beyond),"beyond,",
      sum(checks$sign_changes),"sign changes. Max",max(checks$max_error),"\n")
  if (any(checks$beyond>0)) stop("Inspect ",chr)
  rm(x,y)
  gc()
}
