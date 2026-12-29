# 26_background/section_26m_active_pairs.R
# Is the larger adult H3K27me3 change at ub gains specific to a choice
# of active elements, peak boundaries, or a single pairing of libraries?
# Unit: a fraction of a library in a selected active set, then a log2
# mutant/control change for each pair or collection date.
# Inputs: 26l strata and exact midpoint counts, 25k pair reassignments.
# Outputs: tables/compartment/active with both reconstructions and all pairs.
# Working directory: research/R
# Rscript 26_background/section_26m_active_pairs.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
root <- file.path(peak_result_dir("26_background","tables"),"compartment")
out <- file.path(root,"active")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
study <- readRDS(file.path(root,"strata.rds"))
sites <- study$territory
libraries <- study$libraries[assay=="me3_adult"]
counts <- study$counts[,libraries$id,drop=FALSE]
paired <- fread(if (workbook_start) file.path(overlay_root,"assays/reassignment/me3_active_pairings.tsv") else
                "25_assays/tables/reassignment/me3_active_pairings.tsv")

# 26m.1  Follow an active 50 bp bin into two disjoint sets ----
# A zero overlay means none of the three adult ub call sets overlap
# the bin. An invariant ub call belongs to neither comparison group.
gain <- sites$cls==3L & sites$ovl==1L
none <- sites$cls==3L & sites$ovl==0L
print(sites[gain][1L])
active <- libraries[,.(lib,pair,genotype,readable_total=readable)]
active[,n_up:=colSums(counts[gain,,drop=FALSE])]
active[,n_none:=colSums(counts[none,,drop=FALSE])]
active[,share_up:=n_up/readable_total]
active[,share_none:=n_none/readable_total]
print(active[pair==1L])
print(log2(active[pair==1L & genotype=="mut",share_up]/active[pair==1L & genotype=="ctrl",share_up]))

# 26m.2  Restrict to acetylated bins or select entire peaks ----
# Whole peaks have one label regardless of the number of DiffBind sites
# overlapping them. Bin membership still requires at least 50% readability.
ac <- sites$cls>0L & sites$ac==1L
definitions <- list(
  bin_active3_up_vs_none=list(gain,none),
  bin_K27acpeak_anyclass_up_vs_none=list(ac & sites$ovl==1L,ac & sites$ovl==0L),
  bin_K27acpeak_activeclass_up_vs_none=list(ac & gain,ac & none),
  wholepeak_K27ac_overlaps_up_vs_nocall=list(ac & sites$acpk==1L,ac & sites$acpk==2L))
sets <- rbindlist(lapply(names(definitions),function(current_set) {
  up <- definitions[[current_set]][[1L]]
  background <- definitions[[current_set]][[2L]]
  stopifnot(!any(up & background))
  libraries[,.(lib,genotype,pair,date,definition=current_set,readable_total=readable,
    n_up=colSums(counts[up,,drop=FALSE]),n_none=colSums(counts[background,,drop=FALSE]),
    territory_bins_up=sum(sites$bins[up]),territory_bins_none=sum(sites$bins[background]))]
}))
sets[,`:=`(share_up=n_up/readable_total,share_none=n_none/readable_total)]
areas <- unique(sets[,.(definition,territory_bins_up,territory_bins_none)])
sh <- sets[,!c("territory_bins_up","territory_bins_none")]
stopifnot(all(sh$share_up>0 & sh$share_none>0))
write_precise(sh,file.path(out,"a_me3_cell_shares_by_library.tsv"))

# 26m.3  Pair by number or aggregate within collection date ----
# April 2025 has two samples per genotype. The date estimate uses the
# geometric mean share in each group, so it is invariant to reassignment.
pair_effects <- function(d) {
  ctrl <- d[genotype=="ctrl"][order(pair)]
  mut <- d[genotype=="mut"][order(pair)]
  stopifnot(all(ctrl$pair==1:4),all(mut$pair==1:4))
  alternative <- list(numbered=1:4,swapped_2025=c(1L,2L,4L,3L))
  results <- rbindlist(lapply(names(alternative),function(k) {
    m <- mut[alternative[[k]]]
    stopifnot(all(m$date==ctrl$date))
    data.table(pairing=k,unit=paste0("Ctrl",ctrl$pair,"/Mut",m$pair),date=ctrl$date,
      up=log2(m$share_up/ctrl$share_up),none=log2(m$share_none/ctrl$share_none))
  }))
  dates <- d[,.(pairing="date",unit=date[1L],
      up=mean(log2(share_up[genotype=="mut"]))-mean(log2(share_up[genotype=="ctrl"])),
      none=mean(log2(share_none[genotype=="mut"]))-mean(log2(share_none[genotype=="ctrl"]))),by=date]
  result <- rbind(results,dates,use.names=TRUE)
  result[,up_minus_none:=up-none]
  result
}
effects <- sh[,pair_effects(.SD),by=definition]
effects[,up_larger:=up>none]
effects <- merge(effects,areas,by="definition")
summary <- effects[,.(mean_up=mean(up),mean_none=mean(none),n_units=.N,
                      n_up_larger=sum(up_larger)),by=.(definition,pairing)]
print(summary)
write_precise(effects,file.path(out,"a_me3_up_vs_none_effects.tsv"))
write_precise(summary,file.path(out,"a_me3_up_vs_none_summary.tsv"))

# 26m.4  Compare exact central bases to bins under a common gap filter ----
# Each selected midpoint requires activity without control H3K27me3.
# Keep the 50 bp readability rule even for the exact central base.
valid <- !sites$gap
v <- libraries[,.(name=lib,unit=verifier_unit,genotype,readable=without_gap,
    n_up=colSums(counts[gain & valid,,drop=FALSE]),
    n_none=colSums(counts[none & valid,,drop=FALSE]),ex_tot,ex_up,ex_none)]
v[,`:=`(s_up=n_up/readable,s_none=n_none/readable,sx_up=ex_up/ex_tot,sx_none=ex_none/ex_tot)]
write_precise(v,file.path(out,"a_library_shares.tsv"))
v[,`:=`(pair=libraries$pair,date=libraries$date)]
domains <- colSums(counts[sites$cls==1L & valid,,drop=FALSE])/v$readable
pairs <- rbind(v[,.(pair,date,genotype,definition="bin",share_up=s_up,share_none=s_none)],
              v[,.(pair,date,genotype,definition="exact_midpoint",share_up=sx_up,share_none=sx_none)],
              v[,.(pair,date,genotype,definition="domain",share_up=domains,share_none=domains)])
all_checks <- pairs[,pair_effects(.SD),by=definition]
verify <- all_checks[pairing!="date" | date=="2025-04-01"]
verify[pairing=="date",`:=`(unit="Ctrl3+4/Mut3+4",pairing="date_2025-04-01")]
verify[pairing=="swapped_2025",pairing:="swapped_2025-04-01"]
write_precise(verify[definition!="domain",!"date"],file.path(out,"a_effects.tsv"))
pairing <- verify[definition=="bin" & date=="2025-04-01",
    .(pairing=fcase(pairing=="numbered","numbered",pairing=="date_2025-04-01","date_2v2",default="swapped"),
      pair=unit,active_up=up,active_none=none)]
pairing[,me3_only:=verify[definition=="domain" & date=="2025-04-01",up]]
print(pairing)
write_precise(pairing,file.path(out,"f3_pairing.tsv"))

# 26m.5  Align the three measurement versions by the partner names ----
# The first release saved the two ratios to five significant digits.
# Keep the unrounded estimates beside those printed comparisons.
old <- paired[pairing=="original",.(unit=paste0(sub(".*Late","",ctrl),"/",sub(".*Late","",mut)),
     opus_up=active_up,opus_none=active_none)]
independent <- effects[definition=="bin_active3_up_vs_none" & pairing=="numbered",
                       .(unit,auditor_up=up,auditor_none=none)]
recount <- verify[definition=="bin" & pairing=="numbered",.(unit,verifier_up=up,verifier_none=none)]
joined <- merge(merge(old,independent,by="unit"),recount,by="unit")
stopifnot(nrow(joined)==nrow(old),!anyDuplicated(joined$unit))
write_precise(joined,file.path(out,"active_unrounded.tsv"))
joined[,`:=`(opus_up=as.numeric(sprintf("%.5g",opus_up)),opus_none=as.numeric(sprintf("%.5g",opus_none)))]
write_precise(joined,file.path(out,"a_compare.tsv"))
cat("Saved adult H3K27me3 effects in",out,"\n")
