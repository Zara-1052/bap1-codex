# 31_panels/section_31a4_domain_sensitivity.R
# Does including all tested autosomal domains change the overlap panels?
# Unit  one query-by-target cell with a fixed assay and geometry
# Inputs  31a, 31a3, 31b, 31c chromosome draws and 31e historical target sets
# Outputs  31_panels/tables/homer/domain_{labels_full,label_changes,
#          effects,effect_changes,display_changes}.tsv
# Working directory  research/R. Rscript 31_panels/section_31a4_domain_sensitivity.R
# Run after the main comparisons. Keep this alternative separate from
# each figure edition. A nested domain is allowed to contribute again.

source("31_panels/panel_intervals.R")
source("31_panels/overlap_measures.R")
source("shared/precision.R")
out <- "31_panels/tables/homer"
domain_rows <- fread(file.path(out,"domain_labels.tsv"))
regions <- readRDS("31_panels/tables/panel_regions.rds")
books <- readRDS("31_panels/tables/paper_peaks.rds")$adult
old <- readRDS("31_panels/historical/sets.rds")
weights <- readRDS("31_panels/tables/chromosome_weights.rds")
draws <- 1000000L
seed <- 42L
groups <- c("up","down","invariant")
targets <- list(prior_target=regions$targets$adult$old,bin_mask=regions$targets$adult$by_bin)
whole <- domain_rows[,.(chrom,start,end,up=category=="up",down=category=="down")]
versions <- list(figure=regions$tads,all_autosomal=whole)
assays <- c("K27ac","K27me3","K119ub","ATAC","DEG")
geometries <- c(annotation="summit",full="full",live="archive_full")

# 31a4.1  A domain can be the query or a target
# When TAD gains are the query, the other domains supply the comparison.
# Adding an overlapping domain can change that denominator. When peaks
# are the query, a hidden TAD category can still affect BH adjustment.
domain_sets <- function(u) {
    list(TAD_up=u[up==TRUE],TAD_down=u[down==TRUE],TAD_invariant=u[!up & !down])
}
hits_before <- hits(versions$figure,targets$bin_mask$PC1_up)
hits_after <- hits(versions$all_autosomal,targets$bin_mask$PC1_up)
print(table(selected=versions$figure$up,pc1_gain=hits_before))
print(table(selected=versions$all_autosomal$up,pc1_gain=hits_after))

# 31a4.2  Repeat both orders of masking, then the measured-only restriction
# Match widths within chromosome again after changing the eligible set.
# In both versions use the original 10,000 draws of 19 chromosomes.
results <- list()
for (population in names(versions)) for (method in names(targets)) {
    u <- versions[[population]]
    measured <- hits(u,regions$targets$adult$measured)
    for (name in names(targets[[method]])) {
        hit <- hits(u,targets[[method]][[name]])
        for (side in c("up","down")) for (spec in c("all_tested","measured_only")) {
            keep <- if (spec=="measured_only") measured else rep(TRUE,nrow(u))
            effect <- panel_effect(u[keep],u[[side]][keep],hit[keep],weights)
            row <- data.table(population,method,spec,query=paste0("TAD_",side),target=name)
            results[[length(results)+1L]] <- cbind(row,effect)
        }
    }
}
effects <- rbindlist(results)
write_precise(effects,file.path(out,"domain_effects.tsv"))

# 31a4.3  Recompute complete permutation families, including invisible cells
# One million counts are drawn for every cell. The changed number of
# target hits can alter the sequence consumed by a later draw. Report
# the exact doubled-tail probability in parallel with the Monte Carlo one.
test <- function(population,geometry,mark,queries,comparison,universe) {
    z <- test_label_family(queries,comparison,universe,seed,draws)
    cbind(data.table(population,geometry,mark),z)
}
per_population <- function(population) {
    domains <- versions[[population]]
    sets <- domain_sets(domains)
    legacy <- c(sets,targets$prior_target)
    measured <- c(sets,targets$bin_mask)
    rows <- list()
    rows$original_TAD <- test(population,"archived","TAD",sets,targets$prior_target,domains)
    rows$revised_TAD <- test(population,"fixed","TAD",sets,targets$bin_mask,domains)
    for (name in assays) {
        cat("Testing",population,name,"\n")
        rows[[paste("archived",name)]] <- test(population,"archived",name,old$queries[[name]],
                                                legacy,old$consensus[[name]])
        geometry <- if (name=="DEG") "fixed" else names(geometries)
        for (shape in geometry) {
            u <- if (shape=="fixed") regions$genes$adult else
                 unmasked(peak_regions(books[[name]],geometries[[shape]]),regions$mask)
            q <- setNames(list(u[up==TRUE],u[down==TRUE]),paste0(name,c("_up","_down")))
            rows[[paste(shape,name)]] <- test(population,shape,name,q,measured,u)
        }
    }
    rbindlist(rows)
}
lab <- per_population("figure")
extra <- per_population("all_autosomal")
labels <- rbind(lab,extra)
labels[,visible := QuerySet!="TAD_invariant" & TargetSet!="TAD_invariant"]
write_precise(labels,file.path(out,"domain_labels_full.tsv"))

# 31a4.4  Identify every direction, probability and interval change
# The same physical domains are used in each pair of rows except for
# the previously absent comparison domains. No TAD signal was remeasured.
before_after <- function(d,keys) {
    stopifnot(!anyDuplicated(d,by=c("population",keys)))
    first <- d[population=="figure",!"population"]
    second <- d[population=="all_autosomal",!"population"]
    result <- merge(first,second,by=keys,suffixes=c("_figure","_all"))
    stopifnot(nrow(result)==nrow(first),nrow(result)==nrow(second))
    result[,gap := log2OR_all-log2OR_figure]
    result[,sign_changed := sign(log2OR_all)!=sign(log2OR_figure)]
    result
}
label_changes <- before_after(labels,c("geometry","mark","QuerySet","TargetSet","visible"))
label_changes[,call_changed := (padj_all<.05)!=(padj_figure<.05)]
label_changes[,exact_changed := (exact_adj_all<.05)!=(exact_adj_figure<.05)]
effect_changes <- before_after(effects,c("method","spec","query","target"))
status <- function(a,b) as.integer(a>0)-as.integer(b<0)
effect_changes[,interval_changed := status(lo_all,hi_all)!=status(lo_figure,hi_figure)]
effect_changes[,matched_changed := status(matched_lo_all,matched_hi_all)!=status(matched_lo_figure,matched_hi_figure)]
display <- label_changes[,.(cells=.N,changed_effect=sum(gap!=0),max_abs=max(abs(gap)),
        sign_changes=sum(sign_changed),call_changes=sum(call_changed),
        exact_changes=sum(exact_changed)),by=.(geometry,visible)]
print(display)
print(effect_changes[,.(largest=max(abs(gap)),direction=sum(sign_changed),
                        intervals=sum(interval_changed),matched=sum(matched_changed)),by=.(method,spec)])
write_precise(label_changes,file.path(out,"domain_label_changes.tsv"))
write_precise(effect_changes,file.path(out,"domain_effect_changes.tsv"))
write_precise(display,file.path(out,"domain_display_changes.tsv"))
cat("Saved the assigned and complete-domain analyses in",out,"\n")
