source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
reference <- "../reviews/opus_audit/parmar_method/results"
out <- "29_parmar_method/tables"
verify <- file.path(dirname(reference),"verify/results")
source("verification/chromatin/replay_29pm.R")
workbook <- file.path(retained,"parmar/pgen.1011843.s003.xlsx")
mask_book <- file.path(retained,"parmar/pgen.1011843.s002.xlsx")
stopifnot(unname(tools::md5sum(workbook))=="5426228a6172cd1039fbb778bbc5d2f1",
          unname(tools::md5sum(mask_book))=="cf85492be1dc12609abbf519f3d12609")
dir <- tempfile("pm_check_")
dir.create(dir)
sheets <- readRDS(file.path(out,"S3/submitted.rds"))
reference_sheets <- c(late="3B_late_peak_regions",figure="3D",supplement="S5B")
for (id in names(reference_sheets)) {
  name <- reference_sheets[[id]]
  input <- file.path(reference,"parmar_S3",paste0("parmar_",name,".tsv.gz"))
  x <- copy(sheets[[id]])
  y <- as.data.table(read.delim(input,check.names=FALSE))
  stopifnot(identical(x$Coordinate,y$Coordinate))
  compare_tables(paste0("29pm06_",id),x,y,"Coordinate",names(y)[-1],1e-14,1e-14)
  stopifnot(file.copy(input,file.path(dir,paste0("S3_",name,".tsv.gz"))))
}
# Early 3B was absent from the reviewed exports. Verify it with a
# second file decoder. Recover the exact header error in the log.
pd <- reticulate::import("pandas",convert=FALSE)
early <- as.data.table(reticulate::py_to_r(pd$read_excel(workbook,sheet_name="3B early peak regions")))
early <- early[!is.na(Coordinates)]
stopifnot(!"Coordinate" %in% names(early),names(early)[1]=="Coordinates")
setnames(early,"Coordinates","Coordinate")
stopifnot(identical(early$Coordinate,sheets$early$Coordinate))
compare_tables("29pm06_early",sheets$early,early,"Coordinate",names(early)[-1],1e-14,1e-14)
# Match the recorded 16 coordinate checks by sheet, BED and offset.
history <- readLines(file.path(dirname(reference),"logs/provenance_checks.log"))
checks <- strsplit(grep("^220310index",history,value=TRUE),"\t")
counts <- new("S3/coordinate_counts.tsv")
expected <- rbindlist(lapply(checks,function(x) {
  id <- c("3B early"="early","3B late"="late","3D"="figure","S5B"="supplement")
  data.table(bed=if (grepl("subtracted",x[1])) "subtracted" else "full",
    shift=as.integer(sub("start[+]","",x[2])),sheet=id[[x[3]]],
    n_sheet=as.integer(sub(".*=","",x[4])),n_bed=as.integer(sub(".*=","",x[5])),
    shared=as.integer(sub(".*=","",x[6])))
}))
compare_tables("29pm06_counts",counts,expected,c("bed","shift","sheet"))
s2 <- new("mask_alignment.tsv")
stopifnot(nrow(s2)==272L,sum(s2$end-s2$start)==2165691L,sum(s2$identical_mask)==158L,
   s2[identical_mask==TRUE,sum(end-start)]==1001500L,s2[overlap_bp==0,.N]==113L,
   s2[overlap_bp==0 & main==TRUE,sum(end-start)]==394868L,
   s2[identical_mask==FALSE & main==TRUE,sum(end-start)]==400298L,
   s2[identical_mask==FALSE & overlap_bp>0,source_row]==116)
cat("Mask total, two overlaps definitions, early header and four sheet exports checked\n")

# Recover all ten exploratory candidate fits, then the zero diagnostics
# and five verifier fits. The original R scripts read the historical
# decimal exports. The R sections use the submitted cells directly.
source_sheets <- file.path(reference,"parmar_S3",paste0("parmar_",reference_sheets,c(".tsv.gz")))
replay <- replay_models("code/reverse_engineer_parmar_limma.R",
           c(source_sheets[1:2],file.path(dir,"historical.tsv")))
review <- replay_models("verify/code/s3_limma_check.R",dir)
fitted <- new("S3/candidate_decisions.tsv.gz")
inputs <- readRDS(file.path(out,"S3/age_inputs.rds"))
summary <- new("S3/candidate_summary.tsv")
original <- old("parmar_fig3D_reverse_engineering.tsv")
cols <- names(original)
compare_tables("29pm07_summary",summary[,..cols],original,"candidate",
       c("max_abs_adjP_diff","cor_log10_adjP","calls_agree_0.05","max_abs_logFC_vs_pub"),1e-11,1e-12)
fit_id <- c(rep(c("log","plus_one","cpm","tmm"),each=2),"voom libsize","voom TMM")
for (j in 1:10) {
  item <- fitted[candidate==original$candidate[j]]
  stopifnot(identical(item$Coordinate,sheets$figure$Coordinate))
  matrix <- inputs$values[[fit_id[j]]]
  if (j>=9L) {
    stopifnot(max(abs(matrix$weights-replay$fits[[j]]$weights))<1e-9)
    matrix <- matrix$E
  }
  stopifnot(all(inputs$design==replay$fits[[j]]$design))
  compare_model(paste0("29pm07_fit",j),item,
        list(actual=matrix,reference=replay$fits[[j]]$x),replay$tables[[j]],item[,.(Coordinate)])
}
for (j in 1:6) {
  k <- c(1,2,3,5,7,1)[j]
  item <- fitted[candidate==original$candidate[k]]
  compare_model(paste0("29pm07_review",j),item,NULL,review$tables[[j]],item[,.(Coordinate)])
}
zero <- new("S3/zero_and_family.tsv.gz")
stopifnot(max(abs(zero[positive==TRUE,dropped_zero]-replay$tables[[11]]$adj.P.Val))<1e-12,
          max(abs(zero$with_infinity-replay$tables[[12]]$adj.P.Val))<1e-12,
          max(abs(zero$fitted-replay$tables[[13]]$adj.P.Val))<1e-12)
cat("Drop-zero shared records with changes\n")
print(zero[positive==TRUE,.N,by=.(before=published<.05,after=dropped_zero<.05)])
stopifnot(zero[positive==TRUE,sum(dropped_zero<.05)]==9018L,
          zero[positive==TRUE,sum(published<.05)]==9023L,
          zero[positive==TRUE,sum((published<.05)!=(dropped_zero<.05))]==21L)
# BH bounds use the reported q as an upper bound on each extra p.
# Recompute the cumulative minima directly on the 15,809 values.
extra <- sheets$supplement[!Coordinate %in% zero$Coordinate]
for (name in c("all_large","upper","lower")) {
  other <- switch(name,all_large=rep(1,nrow(extra)),upper=extra$adj.P.Val,lower=rep(0,nrow(extra)))
  raw <- c(replay$tables[[1]]$P.Value,other)
  ranked <- order(raw)
  adjusted <- pmin(1,rev(cummin(rev(raw[ranked]*length(raw)/seq_along(raw)))))
  stopifnot(max(abs(zero[[name]]-adjusted[order(ranked)][seq_len(nrow(zero))]))<1e-12)
}
cat("Rows outside the 19-extra raw P bounds at a 1e-12 numerical margin",
    zero[,sum(published<lower-1e-12 | published>upper+1e-12)],"\n")
units <- new("S3/effect_definitions.tsv.gz")
flags <- new("S3/effect_calls.tsv.gz")
stopifnot(max(abs(units$figure-units$ratio))<1e-13,max(abs(units$supplement-log(2)*units$coefficient))<1e-13,
  all(flags$limma==flags$corrected),sum(flags$limma!=flags$displayed)==164L,
  all(units$adj.P.Val==sheets$figure$adj.P.Val | abs(units$adj.P.Val-sheets$figure$adj.P.Val)<1e-15))
result <- new("S3/threshold_counts.tsv")
print(result)
stopifnot(all(result$down_1.5==c(5321,5321,5357,3764,5357,3764,5357)),
          all(result$up_1.5==c(1967,1967,1995,986,1995,988,1998)))
cat("All effect units, published and corrected 1.5-fold decisions verified\n")
