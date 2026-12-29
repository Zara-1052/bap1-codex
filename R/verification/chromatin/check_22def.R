# Rscript verification/chromatin/check_22def.R from research/R
# Exact fragment and segment counts, keys, ages and signs. For library
# fractions and log2 means allow 5e-12 absolute for summing and decimal
# interchange. The leave-one-out summary is printed to four decimals.
source("verification/chromatin/compare_tables.R")
source("shared/formats.R")
source("22_ubiquitin/bin_annotations.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
out <- "22_ubiquitin/tables"
reference <- "../investigations/ub_composition"
original <- file.path(reference,"results")
audit <- "../reviews/opus_audit/me3_matching/results"
compartment <- file.path(reference,"compartment")

# Geometry, counts and exact segment profiles for the 61-library audit.
compare_tables("22c_territory",file.path(out,"territory_bins.tsv"),file.path(compartment,"territory_bins.tsv"),
               c("cls","pcq","dist"))
x <- fread(file.path(out,"class_counts.tsv"),colClasses=list(character=c("date","unit")))
y <- fread(file.path(audit,"library_counts.tsv"),colClasses=list(character="date"))
test <- x[!mark %in% c("me1","ring1b")]
# The audit predates the fixed P12 inputs. Keep the original fields while
# comparing against the historical half-pair branch. Full version is checked
# on the revised temporal and compartment tables.
original_depth <- rbindlist(lapply(test[stage=="P12",library],function(k) {
  record <- readRDS(file.path(out,"counts/historical",paste0(k,".rds")))
  cbind(library=k,record$counts[,.(n_all,n_q30,n_unique,readable_total)])
}))
test[original_depth,on="library", c("n_all","n_q30","n_unique","readable_total"):=
       list(i.n_all,i.n_q30,i.n_unique,i.readable_total)]
test[,n_auto:=n_unique]
compare_tables("22d_depth",test[,names(y),with=FALSE],y,"library")
by_library <- rbindlist(lapply(test$library,function(k) {
  fresh <- if (test[which(test$library==k),stage]=="P12") {
    readRDS(file.path(out,"historical/segments",paste0(k,".rds")))
  } else readRDS(file.path(out,"counts",paste0(k,".rds")))$segment_counts
  saved <- read_npy(file.path(work,"retained/opus/me3_matching_segments/counts",paste0(k,".npy")))
  stopifnot(length(fresh)==length(saved))
  mismatch <- which(fresh!=saved)
  if (length(mismatch)) stop(k, " segment ",mismatch[1L]-1L," differs")
  data.table(library=k,n=length(saved),different=length(mismatch))
}))
fwrite(by_library,"verification/chromatin/22d_segments.tsv",sep="\t")
cat(nrow(by_library),"libraries ×",unique(by_library$n),"segments exact\n")
for (tag in c("H2AK119ubLate","H3K27acLate","H3K4me3","H3K27me1Late")) {
  expected <- fread(file.path(original,paste0("counts_",tag,".tsv")))
  current <- x[startsWith(library,tag)]
  current[,public_name:=library]
  current[,date:=as.IDate(date)]
  compare_tables(paste0("22d_",tag),current[,names(expected),with=FALSE],expected,"srr")
  territory <- fread(file.path(out,"territory.tsv"))
  computed <- rbind(territory[,.(label=paste0("bp_",cls),n=sum(bp)),by=cls][,!"cls"],
                    territory[ovl!="none",.(label=paste0("bp_ov_",ovl),n=sum(bp)),by=ovl][,!"ovl"])
  previous <- fread(file.path(original,paste0("counts_",tag,"_territory.tsv")),header=FALSE,
                    col.names=c("label","n"))
  compare_tables(paste0("22d_",tag,"_territory"),computed,previous,"label")
}

# The historical overlays use all bins in the numerator. Compare those
# first, then verify that the corrected shares equal the sum over labels
# 0–6 and that all original primary class effects are untouched.
fields <- c(class_names[1:7],"quiet","outside_peaks","ov_up","ov_down","ov_invariant")
compare_tables("22e_shares",file.path(out,"historical/library_shares.tsv"),file.path(original,"library_shares.tsv"),
               "srr",paste0("s_",fields),5e-12)
compare_tables("22e_dates",file.path(out,"historical/date_effects.tsv"),file.path(original,"date_effects.tsv"),
               c("mark","date"),fields,5e-12)
compare_tables("22e_crosstab",file.path(out,"crosstab_counts.tsv"),file.path(original,"crosstab_counts.tsv"),
               c("public_name","cls","ovl"))
compare_tables("22e_crosstab_dates",file.path(out,"crosstab_date_effects.tsv"),
               file.path(original,"crosstab_date_effects.tsv"),c("date","set","cls"),"log2_mut_ctrl",5e-12)
leave <- fread("../reviews/opus_audit/leave_ctrl3_out/leave_ctrl3_out.tsv")
setnames(leave,1L,"class")
compare_tables("22e_without_ctrl3",file.path(out,"leave_ctrl3_out.tsv"),leave,"class",
               c("all_libraries","without_Ctrl3","difference"),5.000001e-5)
revised <- fread(file.path(out,"library_shares.tsv"))
cells <- fread(file.path(out,"class_overlay_counts.tsv.gz"))
for (overlay in c("up","down","invariant")) {
  readable <- cells[cls!="unreadable" & ovl==overlay,.(n=sum(n)),by=library]
  expected <- readable$n[match(revised$public_name,readable$library)]
  stopifnot(all(expected==revised[[paste0("n_ov_",overlay)]]),
            all(expected/revised$readable_total==revised[[paste0("s_ov_",overlay)]] |
                abs(expected/revised$readable_total-revised[[paste0("s_ov_",overlay)]])<1e-15))
}
delta <- fread(file.path(out,"overlay_changes.tsv"))
stopifnot(all(as.matrix(delta[,paste0("change_",fields[1:9]),with=FALSE])==0))
print(delta[,.(max_abs_up=max(abs(change_ov_up)),max_abs_down=max(abs(change_ov_down)),
               max_abs_invariant=max(abs(change_ov_invariant))),by=mark])

# Repeat the full compartment comparison including the earlier half-pair
# records. The me1 and k4 libraries were unaffected by the BAM correction.
for (previous in c(FALSE,TRUE)) {
  source_dir <- if (previous) file.path(compartment,"superseded") else compartment
  measured <- if (previous) file.path(out,"historical/compartment") else file.path(out,"compartment")
  id <- if (previous) "earlier" else "all"
  ref_file <- function(file) {
    path <- file.path(source_dir,paste0(file,if(previous) ".halfpair" else ""))
    if (!file.exists(path)) path <- file.path(compartment,file)
    if (endsWith(path,".gz.halfpair")) fread(cmd=paste("gzip -dc",shQuote(path))) else
      fread(path,na.strings=c("NA",""))
  }
  for (mark in c("ub","ac","me3","k4","me1","ring1b")) {
    f <- paste0("counts_",mark,".tsv.gz")
    compare_tables(paste0("22f_",id,"_",mark),file.path(measured,f),ref_file(f),c("name","pc_ref","cls","pcq","dist"))
  }
  compare_tables(paste0("22f_",id,"_summary"),file.path(measured,"summary.tsv"),ref_file("summary.tsv"),
                 c("mark","age","table","pcq","dist","pcAB"),c("mean","min","max"),5e-12)
  compare_tables(paste0("22f_",id,"_units"),file.path(measured,"unit_effects.tsv"),ref_file("unit_effects.tsv"),
                 c("mark","age","unit","table","pcq","dist","pcAB"),"eff",5e-12)
  compare_tables(paste0("22f_",id,"_matched"),file.path(measured,"matched_contrasts.tsv"),
                 ref_file("matched_contrasts.tsv"),c("focal","pc","mark","age"),
                 c("mean","min","max","territory_Mb"),5e-12)
}
