# 31_panels/historical/section_31p5_crosswise_geometry.R
# Which base-pair denominator did each archived table actually use?
# Unit  the bases covered by each directed pair, after clipping to one shared space
# Inputs  31p1 recovered sets, 31p2 spaces and 31p4 permutation results
# Outputs  31_panels/historical/crosswise/{geometry.tsv,combined.tsv,corrected.tsv,
#          base_changes.tsv,sign_changes.tsv}
# Working directory  research/R. Rscript 31_panels/historical/section_31p5_crosswise_geometry.R

source("31_panels/historical/crosswise_inputs.R")
source("31_panels/historical/crosswise_scores.R")
settings <- fread(file.path(out,"versions.tsv"))
panels <- readRDS(file.path(out,"panels.rds"))
pools <- readRDS(file.path(out,"populations.rds"))
cells <- fread(file.path(out,"statistics.tsv"))
keys <- c("archive","source","target")

# 31p5.1  Keep measured and mask-filtered positions separate --------------
# The June and early July effect sizes were backfilled after the
# permutation runs. Evaluate both geometries. A reduction clips or joins
# intervals, while removing every interval that touches a mask is stricter.
# The runner subtracted the full summed mask even where an interval
# extended past a chromosome. Preserve that denominator only for the
# historical whole-genome export. Use actual valid bases separately.
outside <- as_bed(GenomicRanges::setdiff(as_ranges(mask),as_ranges(genome)))
print(outside)
old_total <- bp(genome)-bp(merge_bed(mask))
stopifnot(bp(clean)-old_total==bp(outside))
write_precise(outside,file.path(out,"off_genome.tsv"))
results <- list()
for (name in setdiff(names(panels),"March")) {
    d <- panels[[name]]
    current_A <- lapply(d$query,unmasked,mask=mask)
    current_B <- lapply(d$target,unmasked,mask=mask)
    all <- if (d$self) current_A else c(current_A,current_B)
    masked_union <- merge_bed(rbindlist(all))
    pool <- if (name%in%names(pools)) pools[[name]]$universe else if (name=="July7") genome else clean
    # The June null used the consensus sets only. The July structure
    # case uses the structure target population. The other two July
    # all-vs-all definitions differ between permutations and backfill.
    backfill <- switch(name,
          June=merge_bed(rbindlist(current_A[grep("consensus",names(current_A))])),
          July6=masked_union,
          July14S=merge_bed(rbindlist(current_B)),
          July7=clean,July14C=clean,September_A=masked_union,September_B=clean)
    direct <- base_pair_grid(d$query,d$target,as_ranges(pool))
    denominator <- if (name %in% c("July7","July14C","September_B")) old_total else NULL
    masked <- base_pair_grid(current_A,current_B,as_ranges(backfill),denominator)
    usable <- if (is.null(denominator)) masked else base_pair_grid(current_A,current_B,as_ranges(backfill))
    results[[name]] <- rbindlist(list(permutation_space=direct,backfill=masked,physical=usable),idcol="definition")
    cat(name,"bases in inferred randomization and printed effect spaces",bp(pool),bp(backfill),"\n")
}
geometry <- rbindlist(results,idcol="archive")
write_precise(geometry,file.path(out,"geometry.tsv"))
by_mask <- merge(geometry[definition=="backfill"],geometry[definition=="physical"],by=keys,
                 suffixes=c("_historical","_physical"))
by_mask <- by_mask[universe_bp_historical!=universe_bp_physical]
by_mask[, `:=`(change_OR=log2OR_physical-log2OR_historical,change_FE=log2FE_physical-log2FE_historical,
               sign_change=sign(log2OR_physical)!=sign(log2OR_historical))]
print(by_mask[,.(pairs=.N,max_OR=max(abs(change_OR)),changed_sign=sum(sign_change)),by=archive])
write_precise(by_mask,file.path(out,"mask_scope.tsv"))

# 31p5.2  Match the original displayed row and column, including omissions -
# The July 14 joins used A and B keys against a B-by-A matrix. The
# unmatched fields disappeared. Show their values by actual pair names
# separately. Do not replace the older release.
selected <- cells[archive!="March"]
combined <- merge(selected,geometry[definition=="backfill"],by=keys,sort=FALSE)
combined[, expected_bp:=round(expected_bp,1)]
for (field in c("log2FE","log2OR","jaccard","overlap_bp","expected_bp")) {
    set(combined,i=which(combined$archive%in%c("July14C","July14S")),j=field,value=NA_real_)
}
published <- combined[,.(archive,QuerySet,TargetSet,Association_Zscore,Pvalue,Padj,log2OE_perm,
                      log2FE,log2OR,jaccard,overlap_bp,expected_bp)]
setorder(published,archive,Padj)
write_precise(published,file.path(out,"combined.tsv"))

# 31p5.3  Pair the actual query with its own randomization and base counts -
# The nominal probabilities are retained, with both testing families
# available. Direct replacement of log2OE leaves the source's stars
# unchanged. A single global BH is an additional sensitivity.
repaired <- merge(selected,geometry[definition=="permutation_space"],by=keys,sort=FALSE)
fixed <- repaired[,.(archive,permuted=source,other=target,n_query,n_target,overlaps,mean,sd,
          standardized,normalized,nominal=p,rounded_within=Pvalue,reported_q=Padj,
          global_from_nominal=raw_global,log2OE=log2_ratio,log2FE,log2OR,jaccard,overlap_bp,
          expected_bp,universe_bp)]
write_precise(fixed,file.path(out,"corrected.tsv"))
delta <- merge(combined[,.(archive,source,target,old_universe=universe_bp,old_bp=overlap_bp,
         old_FE=log2FE,old_OR=log2OR)],repaired[,.(archive,source,target,new_universe=universe_bp,
               new_bp=overlap_bp,new_FE=log2FE,new_OR=log2OR)],by=keys)
delta[, `:=`(unmatched=is.na(old_bp),changed_bp=old_bp!=new_bp,changed_sign=sign(old_OR)!=sign(new_OR))]
print(delta[,.(n=.N,unavailable=sum(unmatched),bp=sum(changed_bp,na.rm=TRUE),
               signs=sum(changed_sign,na.rm=TRUE)),by=archive])
write_precise(delta,file.path(out,"base_changes.tsv"))
signs <- selected[switched==TRUE | call_changed==TRUE,
            .(archive,QuerySet,TargetSet,permuted=source,other=target,
            stored_ratio=log2OE_perm,aligned_ratio=log2_ratio,p,Padj,raw_global,switched,call_changed)]
print(signs[1:4])
write_precise(signs,file.path(out,"sign_changes.tsv"))
cat("Saved",nrow(published),"published comparisons and their alternatives in",out,"\n")
