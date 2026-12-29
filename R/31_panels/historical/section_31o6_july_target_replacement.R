# 31_panels/historical/section_31o6_july_target_replacement.R
# Would the full December TADs change the older July target comparisons?
# Unit is a label test among the July peak, gene and loop sets.
# Inputs are 31o5 arithmetic, the July BEDs and whole domains in 31b.
# Outputs under 31_panels/historical/reconstructed include
# july_whole_domains.tsv, target_effects.tsv and target_summary.tsv.
# Working directory is research/R
# Rscript 31_panels/historical/section_31o6_july_target_replacement.R
#
# Sensitivity to the domain correction alone. December analyses also
# changed the peak definitions. Do not use this as their released table.
source("31_panels/panel_intervals.R")
source("31_panels/overlap_measures.R")
source("shared/precision.R")
out <- "31_panels/historical/reconstructed"
base <- file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"workdir/overlap/runs",
                  "260720_Fig1_HM_in_structure/beds")
earlier <- fread(file.path(out,"arithmetic.tsv"),na.strings="NA")
regions <- readRDS("31_panels/tables/panel_regions.rds")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
seed <- 42L
draws <- 1000000L

# 1. Hold the earlier observed queries and background sizes fixed.
# Replace only the TAD targets. The same masked queries recur across
# the compartment and domain comparisons, so retain every test in the
# corresponding adjustment family. Exclude the TAD-as-query family,
# whose correction is in 31o5.
names_of_families <- unique(earlier[startsWith(TargetSet,"TAD_"),group])
labels <- earlier[group %in% names_of_families]
universe_name <- function(query) sub("_(up|down|invariant)$","_all",query)
from_july <- function(label) {
    folder <- if(startsWith(label,"loops_")) file.path(base,"_old_loops_pre_diffhic") else base
    unmasked(read_autosomes(file.path(folder,paste0(label,".bed"))),regions$mask)
}
members <- unique(c(labels$QuerySet,universe_name(labels$QuerySet)))
queries <- setNames(lapply(members,from_july),members)
targets <- list(TAD_up=regions$tads[up==TRUE,..bed_key],
                TAD_down=regions$tads[down==TRUE,..bed_key],
                TAD_invariant=regions$tads[!up & !down,..bed_key])
print(vapply(targets,nrow,integer(1)))
print(head(queries$ATAC_invariant))

# 2. Recount each query target and each background target once.
# Compare whether a region overlaps any domain in the indicated set.
observations <- rbindlist(lapply(members,function(label) {
    x <- queries[[label]]
    rbindlist(lapply(names(targets),function(name) {
        yes <- hits(x,targets[[name]])
        data.table(input=label,TargetSet=name,n=nrow(x),hit=sum(yes))
    }))
}))
write_precise(observations,file.path(out,"july_target_hits.tsv"))
cells <- labels[,.(group,QuerySet,TargetSet,n_query,n_universe,observed,n_target_in_universe)]
cells[,domain:=startsWith(TargetSet,"TAD_")]
direct <- cells[domain==TRUE]
direct[,background:=universe_name(QuerySet)]
selected <- observations[direct,on=.(input=QuerySet,TargetSet)]
available <- observations[direct,on=.(input=background,TargetSet)]
stopifnot(all(selected$n==direct$n_query),all(available$n==direct$n_universe))
cells[domain==TRUE,observed:=selected$hit]
cells[domain==TRUE,n_target_in_universe:=available$hit]
print(cells[QuerySet=="ATAC_invariant" & domain==TRUE])

# 3. Start each family in the original order, and widen both factors
# before multiplying. Neither missing expectations nor merged TAD
# background counts enter the new denominator.
rerun <- function(group_id) {
    x <- cells[group==group_id]
    set.seed(seed)
    result <- rbindlist(lapply(seq_len(nrow(x)),function(i)
        label_test(as.numeric(x$n_query[i]),x$observed[i],
               x$n_universe[i],as.numeric(x$n_target_in_universe[i]),draws)))
    result[,padj:=p.adjust(p_perm,"BH")]
    result[,exact_adj:=p.adjust(exact_p,"BH")]
    cbind(x[,.(group,QuerySet,TargetSet,domain)],result)
}
changes <- parallel::mclapply(names_of_families,rerun,mc.cores=workers,mc.set.seed=FALSE)
stopifnot(all(vapply(changes,is.data.frame,TRUE)))
now <- rbindlist(changes)
write_precise(now,file.path(out,"july_whole_domains.tsv"))
keys <- c("group","QuerySet","TargetSet")
before <- labels[,.(group,QuerySet,TargetSet,original_hits=observed,
              original_background=n_target_in_universe,original_odds=log2OR,
              original_fold=correct_log2FE,original_q=padj,original_direction=correct_direction)]
comparison <- merge(before,now,by=keys,all=TRUE)
stopifnot(!anyDuplicated(comparison,by=keys),!anyNA(comparison$original_hits+comparison$observed))
comparison[,direction_change:=direction!=original_direction]
comparison[,decision_change:=(padj<.05)!=(original_q<.05)]
summary <- comparison[,.(tests=.N,hit_changes=sum(observed!=original_hits),
     background_changes=sum(n_target_in_universe!=original_background),
     direction_changes=sum(direction_change),decision_changes=sum(decision_change)),by=.(group,domain)]
print(summary)
print(comparison[direction_change | decision_change,.(QuerySet,TargetSet,original_q,padj)])
write_precise(comparison,file.path(out,"target_effects.tsv"))
write_precise(summary,file.path(out,"target_summary.tsv"))
cat("Saved",sum(comparison$domain),"domain and",sum(!comparison$domain),"other comparisons in",out,"\n")
