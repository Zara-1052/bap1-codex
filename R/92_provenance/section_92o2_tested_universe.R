# 92_provenance/section_92o2_tested_universe.R
# Can the source libraries of the adult H2AK119ub tests be identified from peak coordinates?
# Unit  one complete exported test on chr1–19 or X, compared to candidate intervals
# Inputs  92o1 full keys, five DPA sample sheets and individual and shared peak lists
# Outputs  92_provenance/tables/overlay/{sheets,normalized_candidates,library_rules,
#          supplied_peaksets,test_memberships,nearest_sources}.tsv[.gz]
# Working directory  research/R. Rscript 92_provenance/section_92o2_tested_universe.R

source("92_provenance/consensus.R")
dpa <- "/data2/rs_256/workdir/DPA"
epi <- "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi"
out <- "92_provenance/tables/overlay"
keys <- fread(file.path(out,"full_peak_keys.tsv.gz"))
target <- keys[in_export & chrom %in% c(mouse_autosomes,"chrX"),
         .(chrom,start=corrected_start,end,test_row)]
sheet_names <- c("6v6"="K119ubsamples_instance.csv","4v4_v3"="K119ubsamples_instance_v3.csv",
       "names6"="K119ubsamples_instance_peaksonly.csv","names4v3"="K119ubsamples_instance_peaksonly_v3.csv",
       "names4"="K119ubsamples_peakonly_instance.csv")
references <- c("K119ub_consensus.bed","K119ub_consensus_v3.bed","K119ub_ctrl.bed",
                "K119ub_mut.bed","K119ub_ctrl_v3.bed","K119ub_mut_v3.bed")

# 92o2.1  Distinguish a named library from a recoverable measurement ------
# The named comparison has a sample ID, genotype and path even when
# the BAM is unavailable. Keep missing paths as metadata. The peak-only
# sheets lack a Peaks field, so they cannot identify their supplied set.
sheets <- rbindlist(lapply(sheet_names,function(file) fread(file.path(dpa,"samplesheets",file))),
                     idcol="sheet",fill=TRUE)
sheets[,`:=`(sheet_file=sheet_names[sheet],bam_exists=file.exists(bamReads),
             peaks_exist=!is.na(Peaks) & file.exists(Peaks))]
print(sheets[,.(n=.N,bams=sum(bam_exists),calls=sum(peaks_exist)),by=.(sheet,Condition)])
write_precise(sheets,file.path(out,"sheets.tsv"))
found <- list.files(dpa,"_normalized_counts[.]csv$",recursive=TRUE,full.names=TRUE,ignore.case=TRUE)
found <- found[grepl("ub",basename(found),ignore.case=TRUE) & !startsWith(basename(found),"._")]
files <- data.table(file=found,ub119=grepl("119",basename(found)),
              early=grepl("early|P12",found,ignore.case=TRUE))
# The two Milo H2AK119ub tables compare ages among controls. Keep them
# visible but separate from an adult genotype model.
files[,control_development:=grepl("ctrl_dev",basename(file),ignore.case=TRUE)]
files[,adult_genotype_candidate:=ub119 & !early & !control_development]
print(files[ub119==TRUE])
write_precise(files,file.path(out,"normalized_candidates.tsv"))

# 92o2.2  What if DiffBind merged the samples' own peak intervals? --------
# Merge touching calls and require support from at least k distinct
# preparations anywhere in each connected interval. Compare k = 1, 2
# and 3. An equal row count would not establish the same tested sites.
membership <- list()
evaluate <- function(part,selected) {
    bed <- merge_pieces(part,selected)
    close <- matches_within_one(target,bed,1L)
    exact <- matches_within_one(target,bed,0L)
    list(summary=data.table(n_intervals=nrow(bed),export_intervals=nrow(target),
                 bp_jaccard=base_jaccard(part,selected),export_matched_pm1=sum(close),exact=sum(exact)),
         sites=cbind(target,close,exact))
}
rules <- list()
for (id in c("6v6","4v4_v3")) {
    info <- sheets[sheet==id]
    stopifnot(all(info$peaks_exist),!anyDuplicated(info$SampleID))
    libraries <- setNames(lapply(info$Peaks,bed_calls),info$SampleID)
    part <- peak_partition(libraries,target)
    votes <- component_support(part)
    for (k in 1:3) {
        stats <- evaluate(part,votes>=k)
        name <- paste0(id,"_k",k)
        rules[[name]] <- cbind(sheet=id,n_samples=nrow(info),minOverlap=k,stats$summary)
        membership[[name]] <- stats$sites
    }
}
grid <- rbindlist(rules)
print(grid)
write_precise(grid,file.path(out,"library_rules.tsv"))

# 92o2.3  Alternatively, did the lab supply a common interval set? --------
# Use every file in its own right before attempting a combined union.
# Compare endpoints within one base independently of the bp Jaccard.
sets <- setNames(lapply(file.path(epi,references),bed_calls),references)
part <- peak_partition(sets,target)
merged <- "K119ub_ctrl.bed+K119ub_mut.bed merged"
choices <- c(references,merged)
candidates <- list()
for (id in choices) {
    keep <- if (id==merged) part$covered[,"K119ub_ctrl.bed"] | part$covered[,"K119ub_mut.bed"] else
                           part$covered[,id]
    stats <- evaluate(part,keep)
    if (id!=merged) stopifnot(stats$summary$n_intervals==nrow(sets[[id]]))
    candidates[[id]] <- cbind(candidate=id,stats$summary)
    membership[[id]] <- stats$sites
}
supplied <- rbindlist(candidates)
nearest <- rbindlist(list(as_reported=supplied[candidate=="K119ub_consensus.bed"],
                 highest_jaccard=supplied[which.max(bp_jaccard)]),idcol="comparison")
print(nearest)
write_precise(supplied,file.path(out,"supplied_peaksets.tsv"))
write_precise(nearest,file.path(out,"nearest_sources.tsv"))
write_precise(rbindlist(membership,idcol="source"),file.path(out,"test_memberships.tsv.gz"))
cat("Saved",nrow(target),"tests across",length(membership),"candidate sets under",out,"\n")
