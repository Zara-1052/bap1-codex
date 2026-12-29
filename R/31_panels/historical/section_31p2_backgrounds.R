# 31_panels/historical/section_31p2_backgrounds.R
# Which resampling population can generate the archived overlap moments?
# Unit  an eligible background interval and the number of hits it contributes
# Inputs  31p1 interval lists, mm10 mask and chromosome lengths
# Outputs  31_panels/historical/crosswise/{populations.rds,resample_support.tsv,
#          expected_pairs.tsv,expected_candidates.tsv}
# Working directory  research/R. Rscript 31_panels/historical/section_31p2_backgrounds.R

source("31_panels/historical/crosswise_inputs.R")
sets <- readRDS(file.path(out,"panels.rds"))
versions <- fread(file.path(out,"versions.tsv"))

# 31p2.1  Reconstruct plausible choices instead of trusting a NULL slot ---
# The installed crosswise code saved universe=NULL even for supplied
# regions. Recover candidates from actual measured inputs. The working
# choices below also predict the retained means and standard deviations.
# July6 has the same loop and domain sets as July7, whose archive still
# includes invariant loops. July14S tested against the structural targets.
candidates <- list(
   June=list(consensus=merge_bed(rbindlist(sets$June$query[grep("consensus",names(sets$June$query))])),
             all=sets$June$union),
   July6=list(loops_domains=merge_bed(rbindlist(sets$July7$query[grep("TAD|_loops",names(sets$July7$query))])),
              selected=sets$July6$union),
   July14S=list(targets=merge_bed(rbindlist(sets$July14S$target)),all=sets$July14S$union,
                queries=sets$July14S$query_union),
   September_A=list(all=sets$September_A$union))
populations <- support <- estimates <- list()

# 31p2.2  Count pairs per eligible region, including repeated targets ------
# A draw is a simple random sample of N whole regions without replacement.
# If a background region contacts two features, both count toward the draw.
# Its exact mean and finite-population variance follow from the column
# mean and sample variance of these per-region contributions.
for (name in names(candidates)) {
    d <- sets[[name]]
    for (policy in names(candidates[[name]])) {
        universe <- candidates[[name]][[policy]]
        chosen <- policy==names(candidates[[name]])[1L]
        summary <- space_summary(d$query,universe)
        support[[length(support)+1L]] <- cbind(data.table(archive=name,policy,chosen),summary)
        background <- as_ranges(universe)
        counts <- vapply(d$target,function(t) as.integer(countOverlaps(background,as_ranges(t))),
                         integer(nrow(universe)))
        N <- nrow(universe)
        observed <- vapply(d$query,nrow,1L)
        if (chosen) {
            stopifnot(all(observed<=N))
            populations[[name]] <- list(universe=universe,policy=policy,counts=counts)
        }
        for (source in names(d$query)) {
            size <- observed[[source]]
            variance <- size*(1-size/N)*apply(counts,2L,var)
            estimates[[length(estimates)+1L]] <- data.table(archive=name,policy,chosen,source,
                target=colnames(counts),N,n=size,expected=size*colMeans(counts),null_sd=sqrt(variance))
        }
    }
}
space <- rbindlist(support)
expected <- rbindlist(estimates)
print(space[chosen==TRUE,.(N=unique(N),largest=max(n),bp=unique(available_bp),
                     less_than_threefold=sum(small),excluded=sum(oversized)),by=.(archive,policy)])
print(expected[archive=="July6" & source=="adult_down_boundary",
             .(policy,target,N,n,expected,null_sd)])
write_precise(space,file.path(out,"resample_support.tsv"))
write_precise(expected,file.path(out,"expected_candidates.tsv"))
write_precise(expected[chosen==TRUE],file.path(out,"expected_pairs.tsv"))
saveRDS(populations,file.path(out,"populations.rds"))
cat("Saved measured alternatives and finite-population estimates in",out,"\n")
