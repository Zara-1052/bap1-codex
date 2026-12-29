# 38_gene_contacts/section_38v2_mutant_selection.R
# If the other gene is favored at both ages and genotypes, do the signs persist?
# Unit  a reflected triplet on common support in all twelve contact libraries
# Inputs  38n3 shared grid, 38v1 positions and DNA batch differences
# Outputs  tables/synthesis/mutant_{choices.rds,agreement.tsv,omissions.tsv,
#          ranks.tsv,triples.tsv.gz}
# Working directory  research/R
# Rscript 38_gene_contacts/section_38v2_mutant_selection.R

source("38_gene_contacts/ordered_partners.R")
input <- "38_gene_contacts/tables"
out <- file.path(input,"synthesis")
shared <- readRDS(file.path(input,"shared_grid.rds"))
control <- readRDS(file.path(out,"control_coordinates.rds"))
keys <- c("chrom","center","same","other","focal","partner")
cutoffs <- c(1,1.5)
ages <- c("P13","adult")

# 38v2.1  Recover the precise rows surviving common map support -----------
# The two map panels can have different normalized scores at exactly the
# same coordinates. Preserve position identity without reusing scores.
i <- shared$id + 1L
stopifnot(!anyDuplicated(i),all(i<=nrow(control$triplets)))
for (field in keys) stopifnot(all(shared[[field]]==control$triplets[[field]][i]))
index <- control$index[i, ]
changes <- control$changes
cat(length(i),"of",nrow(control$triplets),"triplets survive\n")
maps <- list()
for (genotype in c("ctrl","mut")) for (age in ages) {
    maps[[paste(genotype,age,sep="_")]] <- map_totals(shared,age,genotype)
}
print(head(maps$mut_adult))

# 38v2.2  Select controls alone first, then require mutant agreement -------
# Compare direction with passing the same threshold. Average within each
# focal gene so frequent use of a long gene does not give it more weight.
sets <- agreement <- summaries <- omissions <- list()
for (threshold in cutoffs) {
    condition <- sprintf("other_%.1f",threshold)
    passed <- lapply(maps,function(scores) scores$other > threshold*scores$same)
    normal <- passed$ctrl_P13 & passed$ctrl_adult
    use <- Reduce("&",passed)
    sets[[condition]] <- list(votes=passed, ctrl_both=shared$id[normal], all_four=shared$id[use])
    for (age in ages) {
        name <- paste0("mut_",age)
        d <- maps[[name]][normal]
        d[, focal := shared$focal[normal]]
        d[, direction := other>same]
        d[, passes := other>threshold*same]
        z <- d[, .(direction=mean(direction),passes=mean(passes)),by=focal]
        agreement[[paste(condition,name)]] <- data.table(condition,measured=name,
            triples=nrow(d), genes=nrow(z), same_direction_rows=sum(d$direction),
            direction=mean(z$direction), threshold_agree=mean(z$passes))
    }
    cat(condition,sum(use),"triplets in",uniqueN(shared$focal[use]),"genes\n")

    # 38v2.3  Rebuild the ranks after excluding an autosome ----------------
    # Each deletion changes the weighted rank distribution. To compare
    # outcomes subtract the two gaps within the same chromosome deletion.
    selected <- which(use)
    omitted <- list()
    for (k in 0:19) {
        rows <- selected[shared$chrom[selected]!=paste0("chr",k)]
        values <- lapply(changes,function(y) measure_partners(index[rows,],shared$focal[rows],y)["pooled",])
        effect <- rbind(F=values$F,T=values$T)
        effect <- rbind(effect,"F-T"=values$F-values$T)
        omitted[[k+1L]] <- cbind(data.table(condition,cutoff=threshold,omit=k,
            rows=length(rows),genes=uniqueN(shared$focal[rows]),target=rownames(effect)),as.data.table(effect))
    }
    records <- rbindlist(omitted)
    omissions[[condition]] <- records
    for (label in c("F","T","F-T")) {
        d <- records[target==label]
        stopifnot(identical(d$omit,0:19))
        ci <- genomic_interval(d$rho_gap)
        summaries[[paste(condition,label)]] <- cbind(d[1,.(condition,rows,genes,target,rho_same,rho_other,rho_gap,closer)],
            lo=ci[2],hi=ci[3])
    }
}
# Record every underlying arm score for the 1.5-fold subset. The
# threshold tests the mean of three normalized contacts in each group.
study <- shared[use,c(keys,"id"),with=FALSE]
for (name in names(maps)) {
    z <- maps[[name]][use]
    stopifnot(all(z$other > 1.5*z$same))
    set(study,j=paste0(name,"_same"),value=z$same/3)
    set(study,j=paste0(name,"_other"),value=z$other/3)
}
print(study[1])
intervals <- rbindlist(summaries)
print(intervals)
saveRDS(sets,file.path(out,"mutant_choices.rds"))
write_precise(rbindlist(agreement),file.path(out,"mutant_agreement.tsv"))
write_precise(rbindlist(omissions),file.path(out,"mutant_omissions.tsv"))
write_precise(intervals,file.path(out,"mutant_ranks.tsv"))
write_precise(study,file.path(out,"mutant_triples.tsv.gz"))
cat("Saved all four-group assignments and chromosome-specific rank differences in",out,"\n")
