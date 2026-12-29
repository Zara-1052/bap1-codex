# 92_provenance/section_92m3_union_recheck.R
# Can every control H2AK119ub peak be traced exactly on all reference contigs?
# Unit  one merged interval or original target BED row including Y, M and scaffolds
# Inputs  full control BEDs, 92m2 ranked control subsets and the three Cre masks
# Outputs  92_provenance/tables/consensus/{union_results,union_missing,union_matches}.tsv[.gz]
# Working directory  research/R. Rscript 92_provenance/section_92m3_union_recheck.R

source("92_provenance/consensus.R")
out <- "92_provenance/tables/consensus"
lab <- "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles"
cre <- fread("/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed",header=FALSE,
           col.names=c("chrom","start","end","region"))
best <- fread(file.path(out,"top_subsets.tsv"))[mark=="K119ub" & rank==1L]
target <- fread(file.path(lab,"consensus/Epi/K119ub_ctrl.bed"),header=FALSE,
            select=1:3,col.names=c("chrom","start","end"))
candidates <- Sys.glob(file.path(lab,"*ctrl*H2AK119ub*subtracted.bed"))
a <- strsplit(best$libs,";",fixed=TRUE)[[1]]
stopifnot(length(a)==2L,best$k==1L,all(a %in% basename(candidates)))

# 92m3.1  Include every chromosome in the union ----------------------------
# The earlier provenance scan used chr1–19 and X. This follow-up used
# the files without a chromosome filter and tested both ends exactly.
calls <- setNames(lapply(candidates,function(path)
              fread(path,header=FALSE,select=1:3,col.names=c("chrom","start","end"))),basename(candidates))
genome <- sort(unique(c(target$chrom,unlist(lapply(calls,"[[","chrom")))),method="radix")
part <- peak_partition(calls,target)
compare_union <- function(members) {
    keep <- rowSums(part$covered[,members,drop=FALSE])>=1L
    union <- merge_pieces(part,keep)
    shared <- sum(part$width[keep & part$target])
    total <- sum(part$width[keep | part$target])
    exact <- matches_within_one(target,union,0L)
    close <- matches_within_one(target,union)
    starts <- encoded(union)
    endpoints <- encoded(target)
    hits <- findInterval(endpoints$right,starts$left,left.open=TRUE)-
            findInterval(endpoints$left,starts$right)
    absent <- union[!overlap_calls(union,target)]
    absent[,cre:=overlap_calls(absent,cre)]
    data <- data.table(libraries=length(members),rows=nrow(union),target=nrow(target),
               intersection=shared,union=total,intersections=sum(hits),jaccard=shared/total,exact=sum(exact),near=sum(close),
               missing=nrow(absent),in_cre=sum(absent$cre))
    list(summary=data,missing=absent,matched=cbind(target,exact,close))
}
two <- compare_union(a)
print(two$summary)
print(two$missing[cre==FALSE][1:3])

# 92m3.2  The two-library fit also needs an exclusion rule -----------------
# Compare with the union across every control, then count the intervals
# missing from the reported target that overlap an annotated Cre locus.
six <- compare_union(names(calls))
print(six$summary)
result <- list(two=two,six=six)
for (field in c("summary","missing","matched")) {
    tag <- switch(field,summary="results",missing="missing",matched="matches")
    suffix <- if (field=="summary") ".tsv" else ".tsv.gz"
    rows <- rbindlist(lapply(result,"[[",field),idcol="set")
    write_precise(rows,file.path(out,paste0("union_",tag,suffix)))
}
cat("Saved whole-reference comparisons under",out,"\n")
