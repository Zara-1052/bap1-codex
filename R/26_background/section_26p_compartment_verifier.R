# 26_background/section_26p_compartment_verifier.R
# Which signs survive a second distance rule, different weights, and
# assigning A and B by PC1 sign in place of the outer quintiles?
# Unit: one paired domain-minus-quiet change in log2 share.
# Inputs: 26l counts and 26o reconstructions, 22f historical matched means.
# Outputs: tables/compartment/verification/ with the verifier's estimates,
# the original incomplete comparison and all supported units.
# Working directory: research/R
# Rscript 26_background/section_26p_compartment_verifier.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("26_background/domain_contrasts.R")
root <- file.path(peak_result_dir("26_background","tables"),"compartment")
out <- file.path(root,"verification")
dir.create(out,showWarnings=FALSE)
study <- readRDS(file.path(root,"strata.rds"))
units <- verified_units(study$libraries)
independent <- fread(file.path(root,"comparisons/b_spec_comparison_wide.tsv"))
earlier <- fread("22_ubiquitin/tables/historical/compartment/matched_contrasts.tsv")
assays <- data.table(mark=c("ub","ring1b","me3","me1"),age=c("adult","adult","P12","adult"),
                     assay=c("ub_adult","ring1b_half","me3_p12_half","me1_adult"))

# 26p.1  Estimate a weighted contrast while retaining zero-count cells ----
# All libraries get a pseudocount, even for zero counts. Require both
# kinds of territory. The fragment weights here are raw sums over the
# controls in the unit. This differs from 26n's geometric mean shares.
qu <- recount(study,units,"qu")
qt <- recount(study,units,"qt")
per_unit <- rbind(qu$contrasts,qt$contrasts)
means <- per_unit[,.(mean=mean(value),n_units=.N,n_neg=sum(value<0)),by=.(assay,quintiles,weights,side)]
print(means[weights=="territory" & assay=="ub_adult"])
write_precise(per_unit,file.path(out,"b_per_unit.tsv"))
write_precise(means,file.path(out,"b_means.tsv"))
write_precise(rbind(qu$cells[,quintiles:="qu"],qt$cells[,quintiles:="qt"]),file.path(out,"quintile_cells.tsv.gz"))

# 26p.2  Compare only common units and sides ----
# A complete comparison requires a pair key, a mark, and an age. Also
# distinguish equal-weighting from taking one value per collection.
old <- merge(earlier[focal=="me3_only" & pc!="mid(q2)"],assays,by=c("mark","age"))
old[,side:=fcase(pc=="A(q3-4)","A",pc=="B(q0-1)","B",default="all")]
check <- merge(old[,.(assay,side,opus_mean=mean,opus_n_neg=n_neg)],
    means[weights=="territory" & quintiles=="qu",.(assay,side,verifier_opus_spec=mean,verifier_n_neg=n_neg)],
    by=c("assay","side"))
check <- merge(check,means[weights=="territory" & quintiles=="qt",
                           .(assay,side,verifier_territory_quintiles=mean)],by=c("assay","side"))
check[,diff_opus_spec:=verifier_opus_spec-opus_mean]
check[,diff_territory_vs_opus:=verifier_territory_quintiles-opus_mean]
write_precise(check,file.path(out,"b_compare_opus_means.tsv"))

# The first check lost the RING1B rows by using an incompatible pair
# key. Replay the unharmonized join to show which comparisons are lost.
# Its exact conversion expression was superseded. The documented key
# mismatch and missing set are recoverable from the two library ledgers.
replica <- merge(independent,assays,by=c("mark","age"))
matched <- dcast(per_unit[weights=="territory"],assay+side+unit~quintiles,value.var="value")
keys <- unique(study$libraries[route=="half" & mark=="ring1b",.(unit=original_unit,alternative=review_unit)])
old_key <- copy(matched)
old_key[assay=="ring1b_half",unit:=keys$alternative[match(unit,keys$unit)]]
earliest <- merge(old_key,replica,by=c("assay","side","unit"))
comparison <- merge(matched,replica[,.(assay,side,unit,replica_opus,blind_primary)],
                    by=c("assay","side","unit"))
comparison[,`:=`(akey=unit,side2=side,d_qu_vs_auditor_opus_replica=qu-replica_opus,
               d_qt_vs_auditor_blind_primary=qt-blind_primary)]
missed <- comparison[!earliest,on=c("assay","side","unit")]
stopifnot(nrow(comparison)==nrow(replica),all(missed$assay=="ring1b_half"))
cat("Comparison rows before key reconciliation",nrow(earliest),"after",nrow(comparison),"\n")
write_precise(earliest,file.path(out,"unmatched_pairing_attempt.tsv"))
write_precise(missed,file.path(out,"restored_pairs.tsv"))
write_precise(comparison,file.path(out,"b_compare_auditor_units.tsv"))

# 26p.3  Compare both orientations to the original subset ----
paired <- per_unit[quintiles=="qu" & weights=="territory" & grepl("_(half|full)$",assay)]
paired[,version:=sub("^.*_","",assay)]
paired[,assay:=sub("_(half|full)$","",assay)]
both <- dcast(paired,assay+unit+side~version,value.var="value")
both[,full_minus_half:=full-half]
print(both[abs(full_minus_half)>.03])
write_precise(both,file.path(out,"f1_full_minus_half.tsv"))

# 26p.4  Does the apparent A/B contrast persist when the middle enters? ----
# In the first calculation only the sign and the distance have to match.
# In the second, match quintile as well. Both exclude zero-valued PC1.
# Keep the original q-sign set separately from the added full-pair rows.
signed_units <- units[assay %in% c("ub_adult","ring1b_half","ring1b_full")]
sign_only <- recount(study,signed_units,"none",split_sign=TRUE)
within_q <- recount(study,signed_units,"qu",split_sign=TRUE)
both_signs <- rbindlist(list(sign=sign_only$contrasts,qsign=within_q$contrasts),idcol="definition")
both_signs <- both_signs[weights=="territory",.(assay,unit,side,value,definition)]
write_precise(both_signs,file.path(out,"sign_all_pairs.tsv"))
for (k in c("sign","qsign")) {
  signed <- both_signs[definition==k & (k=="sign" | assay!="ring1b_full"),!"definition"]
  summary <- signed[,.(mean=mean(value),n_neg=sum(value<0),n=.N),by=.(assay,side)]
  print(summary)
  write_precise(signed,file.path(out,paste0("f2_",k,"_per_unit.tsv")))
  write_precise(summary,file.path(out,paste0("f2_",k,"_means.tsv")))
}
cat("Saved alternative PC1 and orientation estimates in",out,"\n")
