# Full local public annotations, profiles, old loop sources and links.
# Keep all anchoring and membership decisions exact. Use 30e's 1e-9
# edgeR bound and 1e-11 for mean CPM, log scores and products of rounded
# inputs. Require identical significance and direction at every loop.
source("verification/contacts/compare.R")
out <- "29_contacts/tables"
reference <- "../investigations/polycomb/results"
prior <- "../investigations/polycomb/earlier/zic_paths"
checks <- list()
read_table <- function(file) fread(file,na.strings=c("NA",""),check.names=FALSE)
tables <- c("zic_gc_atlas.tsv.gz","zic_frank.tsv.gz","zic_minto.tsv.gz","zic_external_nearest.tsv",
   paste0("zic_peaks_",c("ring","ub","ac","me3","atac"),".tsv"),
   paste0("zic_",c("epi_me3","epi_me3_mut","P12_me3","epi_ac","epi_ac_mut","P12_ac"),".tsv"),
   "zic_minto_loops.tsv","zic_lab_loops.tsv","zic_abc.tsv","zic_abc_by_region.tsv")
for (name in tables) {
  a <- read_table(file.path(out,name))
  b <- read_table(file.path(reference,name))
  if (!identical(names(a),names(b))) {
    print(setdiff(names(a),names(b)))
    print(setdiff(names(b),names(a)))
    stop("Column mismatch on ",name)
  }
  exact <- c("left","right","start","end","center","start1","start2","end1","end2","n","resolution",
             "span","order","tss_dist","tss_distance","source_row","nearest_start","nearest_end",
             "signed_distance_to_nearest_center","hits","P7_support","P60_support","width","distance")
  tol <- if (name=="zic_lab_loops.tsv") 1e-9 else 1e-11
  checks[[name]] <- check_columns(a,b,name,exact=exact,tolerance=tol,relative=1e-13)
  if (name %in% c("zic_minto_loops.tsv","zic_lab_loops.tsv")) {
    older <- read_table(file.path(prior,name))
    checks[[paste("earlier",name)]] <- check_columns(a,older,paste("earlier",name),exact=exact,tolerance=tol)
  }
}
# Recreate the file-location checks for both earlier directories.
versions <- fread(file.path(out,"zic_loop_inputs.tsv"))
released <- fread(file.path(reference,"zic_loop_inputs.tsv"))
staged <- fread("../investigations/polycomb/logs/zic_loop_override_inputs.tsv")
for (manifest in list(released,staged)) {
  stopifnot(all(basename(versions$recovered)==basename(manifest$recorded_path)),
            all(versions$recorded_path==manifest$recorded_path),
            all(versions$sha256==manifest$sha256),all(versions$bytes==manifest$bytes))
}
# Separate a changed upstream release from the two file moves.
# Check the first 15 original fields across every row of each map.
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/contacts")
coordinates <- c("chr1","start1","end1","chr2","start2","end2")
for (i in seq_len(nrow(versions))) {
  stage <- versions$age[i]
  old <- fread(versions$recovered[i])
  actual <- digest::digest(file=versions$recovered[i],algo="sha256")
  stopifnot(actual==versions$sha256[i],file.size(versions$recovered[i])==versions$bytes[i])
  refit <- fread(file.path("30_loops/tables",paste0(stage,"_refits.tsv.gz")))[rule=="historical"]
  refit[,c("loop_id","span","significant"):=list(paste0("loop_",seq_len(.N)),start2-start1,FDR<.05)]
  checks[[stage]] <- check_columns(refit,old,paste(stage,"full older release"),
               exact=c(coordinates,"span","resolution"),tolerance=1e-9)
  for (kb in c(5L,10L,25L)) {
    suffix <- paste0(stage,"_",kb,"kb")
    counts <- fread(file.path(retained,paste0("loops_",suffix,".tsv.gz")))
    checks[[suffix]] <- check_columns(refit[resolution==kb*1000L],counts,paste(suffix,"original counts"),
                        fields=c(coordinates,paste0("ctrl_M",1:3),paste0("mut_M",1:3)))
  }
}
write_comparisons(checks,"29z1719.tsv")
