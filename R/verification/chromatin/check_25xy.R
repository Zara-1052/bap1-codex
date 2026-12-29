source("verification/chromatin/compare_printed.R")
source("25_ring1b/ring_windows.R")
out <- "25_ring1b/tables"
origin <- "../reviews/opus_audit/ring1b_propagation"
reference <- file.path(origin,"results")
diffbind <- file.path(reference,"diffbind")
superseded <- file.path(origin,"superseded")
review <- file.path(origin,"verify/results")
logs <- file.path(origin,"logs")
core <- file.path(out,"core")
models <- file.path(out,"models")
lab <- "/data2/rs_256/workdir/DPA/fin_forfigures"
take <- function(path,...) fread(file.path(path,...),na.strings=c("NA",""),integer64="double")
read_effects <- function(path) {
  t <- take(path)
  fields <- tstrsplit(t$key," ",fixed=TRUE)
  t[,peak:=full_key(fields[[1]],fields[[2]],fields[[3]])]
  t[,key:=NULL]
  t
}
# Exact peak IDs and all counts, including zeros from non-autosomes.
# Rounded audit quantities use their published significant figures.
# The only unrounded fraction is an integer ratio in binary64, allowing
# 2e-15 absolute error for archived decimal parsing.
measured <- readRDS(file.path(out,"measurements.rds"))
old <- take(reference,"counts8_fragments_dedup_and_dup.tsv.gz")
fresh <- data.table(peak=measured$peaks$peak)
for (id in measured$libraries$id) {
  fresh[,(id):=measured$paired$dedup[,id]]
  fresh[,(paste0(id,"_withdup")):=measured$paired$withdup[,id]]
}
setnames(old,"key","peak")
compare_tables("25x1_fragments",fresh,old,"peak")
compare_tables("25x1_locus",measured$locus,take(reference,"deletion_counts_dedup.tsv"),"library")
compare_tables("25x1_depth",measured$depth,take(review,"library_totals.tsv"),"library",
               "dup_fraction",atol=2e-15)
compare_tables("25x2_locus",measured$core_bam,take(review,"core_counts_verifier.tsv"),"library")
stopifnot(!any(measured$skipped>0))
direct <- measured$core_bam
stopifnot(identical(direct$core_all,measured$locus$core_all),
          identical(direct$core_dedup,measured$locus$core_dedup),
          identical(direct$flank_all,measured$locus$flank_all),
          identical(direct$flank_dedup,measured$locus$flank_dedup))
# Full direct BAM peak tables were removed. Test them against 20b on
# common autosomal support. Report every difference before refitting.
for (field in c("frag_all","frag_dedup")) {
  other <- if (field=="frag_all") "withdup" else "whole"
  delta <- measured$bam[[field]]-measured$paired[[other]]
  stopifnot(all(delta[measured$autosomes,]==0L))
  print(colSums(delta[measured$autosomes,]!=0))
  print(colSums(delta[!measured$autosomes,]!=0))
}
boundary <- measured$paired$dedup-measured$paired$whole
print(rbind(peaks=colSums(boundary>0L),fragments=colSums(boundary)))
junctions <- take(out,"junctions.tsv")
archive <- grep("junction_like_pairs=",readLines(file.path(logs,"junction_and_headers.log")),value=TRUE)
stopifnot(identical(sub(" .*","",archive),basename(direct$bam)),
          identical(as.numeric(sub(".*junction_like_pairs=([0-9]+).*","\\1",archive)),as.numeric(junctions$junction_like_pairs)),
          identical(as.numeric(sub(".*Mb=","",archive)),as.numeric(junctions$nonproper_pairs_chr14_31_32Mb)),
          junctions[library=="mut1",nearby]==782,
          all(junctions$nonproper_chr14==0),all(junctions$clipped_nearby==0),
          all(junctions$supplementary_nearby==0))
cat("Eight BAM index totals, core counts and junction tests agree.\n")

# Match each historical significant-digit or decimal export exactly.
compare_printed("25y1_dispersion",take(core,"overdispersion.tsv"),
                take(reference,"deletion_retention_overdispersed.tsv"),c("library","fragments","flank_def"),
                "%.4g",exact=c("core","flank"))
p <- take(core,"paired_retention.tsv")
lines <- sprintf("%s %s: mut %d/%d ctrl %d/%d OR %.2f [%.2f,%.2f]",
                 p$fragments,p$pair,p$mut_core,p$mut_flank,p$ctrl_core,p$ctrl_flank,p$retention,
                 p$lo_binom,p$hi_binom)
stopifnot(identical(lines,grep(" p[1-4]: mut",readLines(file.path(logs,"deletion_dedup.log")),value=TRUE)))
pooled <- take(core,"pooled.tsv")
compare_printed("25y1_pooled",pooled[,!c("full_phi","full_lo","full_hi")],
                take(reference,"pooled_deletion_test.tsv"),c("pairs","counts"),"%.4f",
                exact=c("mut_core","mut_flank","ctrl_core","ctrl_flank"))
compare_printed("25y1_direct",take(core,"direct_retention.tsv"),take(review,"core_retention_verifier.tsv"),
                c("counts","test","ref"),"%.4f",c("OR","lo","hi"))
e <- take(core,"enrichment.tsv")
lines <- sprintf("%-12s core_enrich %5.2f flank_enrich %5.2f quiet_enrich %.2f me3_only_enrich %.2f",
                 e$library,e$core_enrich,e$flank_enrich,e$quiet_enrich,e$me3_only_enrich)
stopifnot(identical(lines,grep("^Ring1B",readLines(file.path(logs,"core_enrichment.log")),value=TRUE)))
compare_printed("25y2_background",take(core,"background.tsv")[version=="printed",!"version"],
                take(reference,"deletion_background_reference.tsv"),c("counts","pair"),"%.4f",
                exact=c("core_ctrl","core_mut"))
compare_printed("25y2_other",take(core,"control_sets.tsv")[version=="printed",!"version"],
                take(reference,"retention_vs_other_controls.tsv"),c("counts","reference","test"),"%.4f",
                exact=c("core","flank","ref_core","ref_flank"))
compare_printed("25y3_tracks",take(core,"track_areas.tsv"),
                take(reference,"bigwig_bap1_core_ratio.tsv"),c("file","prep","index"),"%.5g")
cat("Core and background interval claims compare at each retained precision.\n")
