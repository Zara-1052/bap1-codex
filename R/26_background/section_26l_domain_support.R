# 26_background/section_26l_domain_support.R
# Does a change in readable territory explain a change in class shares?
# Unit: one library and counting rule. Pair summaries use one value per
# numbered pair, date summaries one value per genotype and collection.
# Inputs: 26j–k territory, counts and registrations, 25d and 25i3 route counts.
# Outputs: tables/compartment/support, compiled counts by measurable cell
# in strata.rds and the rules connecting the two library naming schemes.
# Working directory: research/R
# Rscript 26_background/section_26l_domain_support.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("26_background/audit_regions.R")
root <- file.path(peak_result_dir("26_background","tables"),"compartment")
out <- file.path(root,"support")
dir.create(out,showWarnings=FALSE)
cells <- readRDS(file.path(root,"territory.rds"))
key <- fread("25_assays/tables/library_key.tsv",na.strings="NA")
samples <- key[mark %in% c("me3","me1","ring1b") | (mark=="ub" & stage=="adult"), library]
estimates <- readRDS("25_assays/tables/all_counts.rds")
orientation <- fread("25_assays/tables/direction/paired_quality.tsv")

# 26l.1  Inspect the denominator before estimating a share ----
# The independent count uses all bins at least half readable. The verifier
# also excludes bins touching gaps. For the local samples keep both sample
# names, even though they represent different conversions of one library.
fragments <- lapply(samples,function(name) readRDS(file.path(root,"counts",paste0(name,".rds"))))
libraries <- rbindlist(lapply(fragments,function(x)cbind(x$library[rep(1L,nrow(x$totals))],x$totals)))
setnames(libraries,c("unit","pair","name","assay"),c("original_unit","original_pair","lib","label"))
libraries[,`:=`(assay=review,pair=number,unit=review_unit)]
libraries[,contrast:=fifelse(assay=="me3_adult",as.character(pair),unit)]
libraries[,review_name:=fifelse(route %in% c("read1","full"),library,lib)]
libraries[,review_assay:=fifelse(route=="common",assay,paste(sub("^ring1b_adult$","ring1b",assay),route,sep="_"))]
libraries[,id:=paste(review_assay,review_name,sep="__")]
stopifnot(!anyDuplicated(libraries$id))
counts <- do.call(cbind,lapply(fragments,"[[","counts"))
colnames(counts) <- libraries$id
stopifnot(all(colSums(counts)==libraries$n_unique))
libraries[,excluded_for_gap:=readable-without_gap]
libraries[,strict_readable:=colSums(counts[cells$cls>0L & !cells$at_half,,drop=FALSE])]
print(libraries[,.(files=.N,gap_exclusions=sum(excluded_for_gap),
                   at_50_percent=sum(readable-strict_readable)),by=.(assay,route)])
write_precise(libraries,file.path(out,"registrations.tsv"))

# 26l.2  Does duplicate removal change the fraction of pairs recovered? ----
# Filter first. With many repeated endpoints the unique fraction retained
# in a half can exceed the raw proportion retained. Include the two P12
# assays used only for the timing study, to check the same failure there.
duplicate <- estimates[version=="historical" | (version=="full" & input=="lab_bam" &
                                              mark %in% c("ring1b","me3")),
    .(version,library,name,mark,date,genotype,raw=n_raw,mapq30_rows=n_mapq30,unique=n_unique,
      dup_fraction=1-n_unique/n_mapq30)]
duplicate[,input_file:=fifelse(version=="historical",paste0("fragments/",name,".parquet"),
                                paste0("bam_fragments/",library,".parquet"))]
write_precise(duplicate,file.path(out,"duplicate_rates.tsv"))
identities <- merge(unique(libraries[route=="half",.(library,lib)]),orientation,by="library")
identity <- identities[,.(half=lib,full=library,n_half=n_opus,n_full,n_full_fwd1=n_full_fwd_r1,
                      half_keys_in_full=frac_opus_keys_in_full,
                      half_equals_full_fwd1_multiset=opus_equals_full_fwd_r1_multiset)]
print(identity[,.(minimum=min(n_half/n_full),maximum=max(n_half/n_full),same_multiset=sum(half_equals_full_fwd1_multiset))])
write_precise(identity,file.path(out,"full_vs_half_identity.tsv"))

# 26l.3  Shift from bin addresses to class proportions ----
# Start with one library. The fraction for a class counts only readable
# molecules in its denominator. A bin can belong to only one primary class.
class_fraction <- function(n,readable) {
  keep <- which(readable)
  n_class <- rowsum(matrix(n[keep],ncol=1L),cells$cls[keep])
  total <- sum(n_class)
  data.table(cls=review_classes[1L+as.integer(rownames(n_class))],n=n_class[,1L],
             readable_total=total,share=n_class[,1L]/total)
}
example <- match("H2AK119ubLateCtrl1",libraries$library)
print(class_fraction(counts[,example],cells$cls>0L))
masks <- list(readable=cells$cls>0L,strict=cells$cls>0L & !cells$at_half,
              without_gap=cells$cls>0L & !cells$gap)
sh <- rbindlist(lapply(names(masks),function(mask)
  rbindlist(lapply(seq_len(ncol(counts)),function(j)
    cbind(libraries[j,.(lib,assay,genotype,unit,pair,route)],mask,
          class_fraction(counts[,j],masks[[mask]]))))))
primary <- sh[mask=="readable" & route %in% c("common","half"),!c("mask","route")]
stopifnot(all(primary$share>0))
write_precise(primary,file.path(out,"class_shares_by_library.tsv"))
write_precise(sh,file.path(out,"class_share_variants.tsv.gz"))

# Sum quiet counts within each library before taking logs. For each unit
# average the log shares within genotype and subtract control from mutant.
quiet <- sh[cls %in% c("quiet_inter","quiet_genic"),
   .(share=sum(share),n=sum(n),readable_total=readable_total[1L],cls="quiet"),
   by=.(lib,assay,unit,pair,genotype,mask,route)]
both <- rbind(sh,quiet,use.names=TRUE)
both[,l2:=log2(share)]
change <- function(d,keys) d[,.(log2_mut_ctrl=mean(l2[genotype=="mut"])-mean(l2[genotype=="ctrl"])),by=keys]
date <- change(both,c("assay","unit","cls","route","mask"))
pair <- change(both,c("assay","pair","cls","route","mask"))
as_reported <- function(x) x[cls!="quiet" & mask=="readable" & route %in% c("common","half"),!c("route","mask")]
write_precise(as_reported(date),file.path(out,"class_effects_by_date_or_unit.tsv"))
write_precise(as_reported(pair),file.path(out,"class_effects_by_numbered_pair.tsv"))
write_precise(date,file.path(out,"class_effects_date_variants.tsv"))
write_precise(pair,file.path(out,"class_effects_pair_variants.tsv"))
print(date[assay=="ub_adult" & mask=="readable",.(mean=mean(log2_mut_ctrl)),by=cls])
print(pair[assay=="me3_adult" & cls=="me3_only" & mask=="readable"])

# 26l.4  Inspect four coarse classes under both pair conversions ----
# The verifier merged all peak/flank labels outside quiet, me3-only and
# active. Compare the same library to itself before a genotype contrast.
groups <- list(quiet=c(6L,7L),me3_only=1L,active=3L,other=c(2L,4L,5L))
coarse <- copy(libraries[,.(id,assay=review_assay,unit=verifier_unit,genotype,library,route,n_unique,without_gap)])
for (label in names(groups)) {
  used <- cells$cls %in% groups[[label]] & !cells$gap
  coarse[,(label):=colSums(counts[used,,drop=FALSE])/without_gap]
}
for (k in 0:3) {
  used <- cells$cls==3L & !cells$gap & cells$ovl==k
  label <- paste0("active_",c("none","up","down","inv")[k+1L])
  coarse[,(label):=colSums(counts[used,,drop=FALSE])/without_gap]
}
write_precise(coarse,file.path(out,"coarse_classes.tsv"))
half_file <- coarse[route=="half"]
full_file <- coarse[route=="full"][match(half_file$library,library)]
stopifnot(identical(full_file$library,half_file$library),all(full_file$unit==half_file$unit),all(full_file$genotype==half_file$genotype))
comparison <- half_file[,.(assay=sub("_half$","",assay),unit,genotype,half=id,unique_half=n_unique)]
comparison[,`:=`(full=full_file$id,unique_full=full_file$n_unique)]
comparison[,unique_ratio:=unique_half/unique_full]
for (k in names(groups)) {
  comparison[,(paste0("sh_half_",k)):=half_file[[k]]]
  comparison[,(paste0("sh_full_",k)):=full_file[[k]]]
}
for (k in c(names(groups),grep("^active_",names(half_file),value=TRUE))) {
  comparison[,(paste0("log2_half_over_full_",k)):=log2(half_file[[k]]/full_file[[k]])]
}
# Keep both effects even when they have opposite signs.
paired <- melt(coarse[route %in% c("half","full")],measure.vars=names(groups),
               variable.name="cls",variable.factor=FALSE)
paired[,assay:=sub("_(half|full)$","",assay)]
paired[,l2:=log2(value)]
delta <- change(paired,c("assay","unit","cls","route"))
effects <- dcast(delta,assay+unit+cls~route,value.var="log2_mut_ctrl")
effects[,full_minus_half:=full-half]
write_precise(comparison,file.path(out,"f1_class_share_half_vs_full.tsv"))
write_precise(effects,file.path(out,"f1_class_effects_half_vs_full.tsv"))
print(effects[order(-abs(full_minus_half))][1:4])

# 26l.5  Save all counts at the finest resolution required for matching ----
# Pool chromosomes only after preserving every group used by the later
# specifications. Keep the exact 25 kb ID and bin addresses in 26j–k.
columns <- c("cls","ovl","db","ac","acpk","old_dist","gap","at_half","bins50",
             "bins25","qu","qt","polarity","integer_sign","base_qu")
cells[,stratum:=.GRP,by=columns]
strata <- cells[,.(bins=sum(bins),first_cell=id[1L]),by=c("stratum",columns)]
collapsed <- rowsum(counts,cells$stratum,reorder=FALSE)
stopifnot(all(strata$stratum==seq_len(nrow(strata))),all(colSums(collapsed)==libraries$n_unique))
saveRDS(list(territory=strata,counts=collapsed,libraries=libraries),file.path(root,"strata.rds"))
cat(nrow(strata),"strata and",ncol(collapsed),"count vectors. Saved",out,"\n")
