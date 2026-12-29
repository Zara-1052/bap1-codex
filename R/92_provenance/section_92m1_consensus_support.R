# 92_provenance/section_92m1_consensus_support.R
# Did the control consensus require a second supporting library at every base?
# Unit  one autosomal or chrX consensus interval and its underlying bp
# Inputs  92l2 audit of laboratory peak files and control and mutant consensus BEDs
# Outputs  92_provenance/tables/consensus/{support_*,rules,summary}.tsv[.gz]
#          and partitions/ with per-library support for each genomic piece
# Working directory  research/R. Rscript 92_provenance/section_92m1_consensus_support.R

source("92_provenance/consensus.R")
epi <- "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi"
out <- "92_provenance/tables/consensus"
registry <- fread(file.path(out,"registry.tsv"))[use==TRUE]
folder <- file.path(out,"partitions")
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
marks <- c("K27me3","K27ac","K4me3","K119ub","ATAC")

# 92m1.1  Require separate library support for each reported interval -------
# Begin with H3K27me3. If a target overlaps a control peak at one end,
# its other end can still lack supporting bases. Test both questions.
evaluate_consensus <- function(k) {
    path <- file.path(epi,paste0(k,"_ctrl.bed"))
    target <- bed_calls(path)
    other <- bed_calls(file.path(epi,paste0(k,"_mut.bed")))
    control <- registry[mark==k & genotype=="ctrl"]
    mutant <- registry[mark==k & genotype=="mut"]
    libraries <- setNames(lapply(control$path,bed_calls),control$file)
    alternative <- setNames(lapply(mutant$path,bed_calls),mutant$file)
    count_support <- function(calls) vapply(calls,function(x)
                      overlap_calls(target,x),logical(nrow(target)))
    observed <- count_support(libraries)
    comparison <- count_support(alternative)
    support <- copy(target)
    support[,`:=`(n_ctrl_libs=rowSums(observed),n_mut_libs=rowSums(comparison))]
    print(support[order(n_ctrl_libs)][1:2])
    write_precise(support,file.path(out,paste0("support_",k,".tsv.gz")))

    # 92m1.2  Measure support in bases before assigning a generating rule -----
    # Keep the control and mutant peak calls separate. Mutant-only
    # coverage would contradict a control-only origin.
    sets <- c(libraries,alternative,list(mut_target=other))
    all <- peak_partition(sets,target)
    ctrl <- rowSums(all$covered[,control$file,drop=FALSE])>0
    mut <- rowSums(all$covered[,mutant$file,drop=FALSE])>0
    bp <- sum(all$width[all$target])
    record <- data.table(mark=k,consensus_file=path,n_intervals=nrow(target),bp=bp,
        n_ctrl_libs=nrow(control),n_mut_libs=nrow(mutant),
        ctrl_libs=paste(control$file,collapse=";"),mut_libs=paste(mutant$file,collapse=";"),
        frac_cons_bp_covered_by_ctrl_union=sum(all$width[all$target & ctrl])/bp,
        frac_cons_bp_only_in_mut_peaks=sum(all$width[all$target & !ctrl & mut])/bp,
        support_ctrl_min=min(support$n_ctrl_libs),support_ctrl_median=median(support$n_ctrl_libs),
        frac_intervals_ctrl_support_0=mean(support$n_ctrl_libs==0),
        frac_intervals_ctrl_support_1=mean(support$n_ctrl_libs==1),
        frac_intervals_ctrl_support_ge2=mean(support$n_ctrl_libs>=2),
        mut_consensus_jaccard_vs_ctrl=base_jaccard(all,all$covered[,"mut_target"]))

    # 92m1.3  Distinguish a union component from its well-covered core -----
    # Preserve the candidate coverage and all ties. Select by unrounded
    # Jaccard in increasing cutoff order, testing the component rule first.
    part <- peak_partition(libraries,target)
    depth <- rowSums(part$covered)
    component <- component_support(part)
    saveRDS(list(target=target,part=part,control_hits=observed,mutant_hits=comparison),
           file.path(folder,paste0(k,".rds")))
    results <- list()
    for (minimum in seq_len(nrow(control))) {
        choices <- list(merge=component>=minimum,multi=depth>=minimum)
        for (type in names(choices)) {
            selected <- choices[[type]]
            if (!any(selected)) next
            regions <- merge_pieces(part,selected)
            label <- paste0(type,"_k",minimum)
            results[[label]] <- data.table(mark=k,rule=label,n=nrow(regions),
                 jaccard=base_jaccard(part,selected),
                 exact_pm1=sum(matches_within_one(target,regions)),
                 same_bases=sum(matches_within_one(target,regions,0L)))
        }
    }
    rules <- rbindlist(results)
    winner <- rules[which.max(jaccard)]
    record[,`:=`(best_rule=winner$rule,best_jaccard=winner$jaccard)]
    print(winner)
    list(record=record,rules=rules)
}
first <- evaluate_consensus("K27me3")
print(first$rules)
all_marks <- c(list(first),lapply(marks[-1L],evaluate_consensus))
summary <- rbindlist(lapply(all_marks,"[[","record"))
rules <- rbindlist(lapply(all_marks,"[[","rules"))
print(summary[,.(mark,n_intervals,frac_intervals_ctrl_support_1,best_rule,best_jaccard)])
write_precise(summary,file.path(out,"summary.tsv"))
write_precise(rules,file.path(out,"rules.tsv"))
cat("Saved",nrow(rules),"proposed threshold rules under",out,"\n")
