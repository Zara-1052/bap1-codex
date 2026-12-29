# 31_panels/section_31a6_width_effects.R
# Are adult chromatin, RNA or loop associations sensitive to the fixed-width PC1 denominator?
# Unit  a printed or hidden adult 1C or 2E comparison, or a chromosome resampling contrast
# Inputs  31a5 targets and 31b–h masks, assignments, complete peak tests and chromosome weights
# Outputs  tables/homer/width_{tests,test_changes,effects,effect_changes}.tsv
# Working directory  research/R. Rscript 31_panels/section_31a6_width_effects.R

source("31_panels/panel_intervals.R")
source("31_panels/overlap_measures.R")
source("shared/precision.R")
tables <- "31_panels/tables"
out <- file.path(tables,"homer")
regions <- readRDS(file.path(tables,"panel_regions.rds"))
revised <- readRDS(file.path(out,"width_bins.rds"))
books <- readRDS(file.path(tables,"paper_peaks.rds"))$adult
complete <- readRDS(file.path(tables,"adult_tests.rds"))
previous <- readRDS("31_panels/historical/sets.rds")
members <- readRDS(file.path(tables,"adult_units.rds"))
weights <- readRDS(file.path(tables,"chromosome_weights.rds"))
loop_sets <- fread("30_loops/tables/membership.tsv.gz")
options <- list(homer=regions$targets$adult,bed=revised$targets)
assays <- c("K27ac","K27me3","K119ub","ATAC","DEG")
shapes <- c(annotation="summit",full="full",live="archive_full")
sides <- c("up","down")
domains <- regions$tads
tad_queries <- list(TAD_up=domains[up==TRUE],TAD_down=domains[down==TRUE],
                    TAD_invariant=domains[!up & !down])
anchors <- unique_arms(loop_sets[rule=="lab"],regions$mask,mask_before_merge=FALSE)
anchors <- unmasked(anchors,regions$mask)
anchor_queries <- list(anchors_up=anchors[up==TRUE],anchors_down=anchors[down==TRUE],
                       anchors_invariant=anchors[invariant==TRUE])
seed <- 42L
draws <- 1000000L

# 31a6.1  Repeat each test including the neutral TAD category when relevant
# The new adult input can change the number of PC1 targets. Use the same
# RNG seed and query order within each family. Unequal margins need not
# use identical draws, so compare exact doubled tails as well.
label_comparison <- function(population,geometry,mark,queries,targets,universe) {
    value <- test_label_family(queries,targets,universe,seed,draws)
    cbind(data.table(population,geometry,mark),value)
}
results <- list()
for (name in names(options)) {
    pc <- options[[name]]
    old <- c(tad_queries,pc$old)
    new <- c(tad_queries,pc$by_bin)
    test <- list()
    for (mark in assays) {
        cat("Repeating",name,mark,"families\n")
        test[[paste("prior",mark)]] <- label_comparison(name,"archived",mark,
                            previous$queries[[mark]],old,previous$consensus[[mark]])
        for (shape in if(mark=="DEG") "fixed" else names(shapes)) {
            u <- if (shape=="fixed") regions$genes$adult else
                 unmasked(peak_regions(books[[mark]],shapes[[shape]]),regions$mask)
            query <- setNames(list(u[up==TRUE],u[down==TRUE]),paste0(mark,"_",sides))
            test[[paste(shape,mark)]] <- label_comparison(name,shape,mark,query,new,u)
        }
    }
    test$old_tad <- label_comparison(name,"archived","TAD",tad_queries,pc$old,domains)
    test$new_tad <- label_comparison(name,"fixed","TAD",tad_queries,pc$by_bin,domains)
    test$old_loop <- label_comparison(name,"archived","loops",previous$loop_targets,pc$old,
                                      previous$consensus$loops)
    test$new_loop <- label_comparison(name,"fixed","anchors",anchor_queries,pc$by_bin,anchors)
    results[[name]] <- rbindlist(test)
}
tests <- rbindlist(results)
tests[,visible := QuerySet!="TAD_invariant" & TargetSet!="TAD_invariant"]
write_precise(tests,file.path(out,"width_tests.tsv"))

# 31a6.2  For interval effects only the changing PC1 labels need a new fit
# A and B memberships are identical after the width change. Retain
# the old and the individual-bin mask, and the restriction to at least
# one measurable PC1 bin. Recompute both adjusted and unadjusted widths.
states <- c("PC1_up","PC1_down")
stopifnot(identical(options$homer$by_bin$A_cmpt,options$bed$by_bin$A_cmpt) ||
          isTRUE(all.equal(options$homer$by_bin$A_cmpt,options$bed$by_bin$A_cmpt)))
stopifnot(isTRUE(all.equal(options$homer$by_bin$B_cmpt,options$bed$by_bin$B_cmpt)))
compare <- function(d,mark,geometry,method="by_bin",spec="all_tested",match_width=TRUE) {
    if (spec=="measured_only") d <- d[hits(d,regions$targets$adult$measured)]
    directions <- if (mark=="loops") c(sides,"invariant") else sides
    rows <- list()
    for (population in names(options)) for (target in states) {
        flag <- hits(d,options[[population]][[method]][[target]])
        for (side in directions) {
            value <- panel_effect(d,d[[side]],flag,weights,match_width=match_width)
            desc <- data.table(population,method,spec,geometry,query=paste0(mark,"_",side),target)
            rows[[length(rows)+1L]] <- cbind(desc,value)
        }
    }
    rbindlist(rows)
}
effects <- list()
for (mark in names(members)) {
    for (method in c("old","by_bin")) for (spec in c("all_tested","measured_only")) {
        key <- paste("31g",mark,method,spec)
        effects[[key]] <- compare(members[[mark]],mark,"31g",method,spec)
    }
}
for (rule_name in c("historical","finest","singleton","cluster","old_choice_bed","lab")) {
    u <- unique_arms(loop_sets[rule==rule_name],regions$mask)
    key <- paste0("loop_",rule_name)
    effects[[key]] <- compare(u,"loops",key)
}
for (mark in names(books)) for (source in c("paper","all_tests")) {
    data <- if (source=="paper") books[[mark]] else complete[[mark]]
    forms <- if (source=="paper") c("full","summit","cap") else c("full","cap")
    for (shape in forms) {
        key <- paste(source,shape,sep="_")
        u <- unmasked(peak_regions(data,shape),regions$mask)
        effects[[paste(key,mark)]] <- compare(u,mark,key,match_width=FALSE)
    }
}
effect <- rbindlist(effects,fill=TRUE)
write_precise(effect,file.path(out,"width_effects.tsv"))

# 31a6.3  Separate cutoff changes from changes in the point estimate
paired <- function(d,keys) {
    stopifnot(!anyDuplicated(d,by=c("population",keys)))
    z <- merge(d[population=="homer",!"population"],d[population=="bed",!"population"],
               by=keys,suffixes=c("_homer","_bed"))
    stopifnot(2L*nrow(z)==nrow(d))
    z[,delta := log2OR_bed-log2OR_homer]
    z[,sign_change := sign(log2OR_homer)!=sign(log2OR_bed)]
    z
}
labels <- paired(tests,c("geometry","mark","QuerySet","TargetSet","visible"))
labels[,test_change := (padj_homer<.05)!=(padj_bed<.05)]
labels[,exact_change := (exact_adj_homer<.05)!=(exact_adj_bed<.05)]
effects <- paired(effect,c("method","spec","geometry","query","target"))
decision <- function(left,right) as.integer(left>0)-as.integer(right<0)
effects[,interval_change := decision(lo_homer,hi_homer)!=decision(lo_bed,hi_bed)]
effects[,matched_change := decision(matched_lo_homer,matched_hi_homer)!=decision(matched_lo_bed,matched_hi_bed)]
print(labels[,.(n=.N,signs=sum(sign_change),decisions=sum(test_change),
             exact=sum(exact_change),largest=max(abs(delta))),by=visible])
print(effects[,.(n=.N,signs=sum(sign_change),intervals=sum(interval_change),
                   matched=sum(matched_change,na.rm=TRUE),largest=max(abs(delta)))])
write_precise(labels,file.path(out,"width_test_changes.tsv"))
write_precise(effects,file.path(out,"width_effect_changes.tsv"))
cat("Saved both PC1 width conventions and every affected adult comparison in",out,"\n")
