# 92_provenance/section_92e3_ring_sensitivity.R
# Can uneven coordinate duplication explain the RING1B comparison?
# Unit  RING1B pair or early H3K27me3 date, within each of two focal classes
# Inputs  92e–e2 counts and territory, retained full and former RING1B archives
# Outputs  92_provenance/tables/compartment/{ring_*,strict_*,containment.tsv}
# Working directory  research/R. Rscript 92_provenance/section_92e3_ring_sensitivity.R

source("92_provenance/mask_counts.R")
out <- "92_provenance/tables/compartment"
territory <- fread(file.path(out,"territory.tsv"))[territory=="all"]
cells <- fread(file.path(out,"quality_counts.tsv.gz"),colClasses=list(character="unit"))
registry <- fread("92_provenance/tables/templates/sources.tsv")
ring <- registry[mark=="RING1B_adult"]
pc_groups <- list(all=0:4,"B(q0-1)"=0:1,"A(q3-4)"=3:4)

# 92e3.1  Verify the correspondence between RING1B filenames ----------------
# Compare distinct chromosome 19 coordinate keys in all eight by eight
# combinations. A half-pair archive should be contained in its own full file.
chr19_keys <- function(path) {
    d <- as.data.table(read_parquet(path,c("ch","left","span")))[ch==19L]
    unique(as.numeric(d$left)*65536+d$span)
}
full <- lapply(ring$reference,chr19_keys)
matches <- rbindlist(lapply(seq_len(nrow(ring)),function(i) {
    half <- chr19_keys(ring$positive[i])
    data.table(name=ring$opus[i],sample=ring$sample,source=ring$reference,
       containment=vapply(full,function(x) mean(half %in% x),0))
}))
matches[,rank:=frank(-containment,ties.method="min"),by=name]
best <- matches[rank==1L]
stopifnot(nrow(best)==8,!anyDuplicated(best$sample),all(best$containment==1))
print(matches[rank<=2L,.(name,sample,rank,containment)])
write_precise(matches,file.path(out,"containment.tsv"))
current <- registry[mark %in% c("RING1B_adult","H3K27me3"),.(name=opus,assigned=sample)]
stopifnot(all(best$sample==current[best,on="name",assigned]))

# 92e3.2  Match within supported cells in every library of the unit ---------
# The stricter check requires both focal and quiet counts to be positive
# in every library. Combine the two quiet categories before taking logs.
strict <- function(x,area,label) {
    x <- copy(x[cls!="unreadable" & pcq>=0L])
    x[,total:=sum(n),by=name]
    x[,category:=ifelse(cls %in% c("quiet_inter","quiet_genic"),"quiet",cls)]
    halves <- x[,.(n=sum(n),total=total[1]),by=.(name,unit,genotype,category,pcq,dist)]
    halves[,score:=log2((n+.5)/total)]
    by_lib <- dcast(halves,name+unit+genotype+pcq+dist~category,value.var="score")
    active <- by_lib[is.finite(get(label)) & is.finite(quiet)]
    active[,difference:=get(label)-quiet]
    size <- x[,.(expected=uniqueN(name)),by=unit]
    grouped <- active[,.(amount=mean(difference[genotype=="mut"])-mean(difference[genotype=="ctrl"]),
                        available=.N),by=.(unit,pcq,dist)]
    grouped[size,on="unit",expected:=i.expected]
    grouped[area[cls==label],on=.(pcq,dist),weight:=i.bins]
    keep <- grouped[available==expected & is.finite(amount) & weight>0]
    rbindlist(lapply(names(pc_groups),function(pc)
        keep[pcq %in% pc_groups[[pc]],.(focal=label,pc=pc,contrast=weighted.mean(amount,weight),cells=.N),by=unit]))
}
d <- cells[mark %in% c("ring1b","me3") & version %in% c("half","both","left")]
units <- d[,rbind(strict(.SD,territory,"active"),strict(.SD,territory,"me3_only")),by=.(mark,version)]
units[mark=="me3",mark:="me3_P12"]
units[,source:=ifelse(version=="half","half","full")]
both <- units[version!="left"]
means <- both[,.(mean=mean(contrast),min=min(contrast),max=max(contrast),n_units=.N,n_neg=sum(contrast<0)),
               by=.(mark,focal,pc,source)]
left <- units[version!="both" & mark=="ring1b" & pc=="all"]
left[,kind:=source]
alt <- left[,.(mean=mean(contrast),min=min(contrast),max=max(contrast),n_neg=sum(contrast<0)),by=.(focal,kind)]
print(alt)
write_precise(both,file.path(out,"strict_pairs.tsv"))
write_precise(means,file.path(out,"strict_summary.tsv"))
write_precise(left,file.path(out,"ring_left_units.tsv"))
write_precise(alt,file.path(out,"ring_left_summary.tsv"))

# 92e3.3  Hold read quality fixed when testing duplicate collapse ----------
# Compare every pair and report the coordinate-retention ratio in the
# same direction. The half-pair anchor tests the earlier pathway.
labels <- c(half="half_dedup",both="full_dedup",all_copies="full_nodedup")
x <- cells[mark=="ring1b" & version %in% names(labels)]
numbers <- rbindlist(lapply(ring$opus,function(id) {
    qc <- readRDS(file.path(out,"per_library",paste0(id,".rds")))$quality
    data.table(name=id,version=names(labels),n_q30=unname(qc[names(labels)]))
}))
summary <- x[,.(n_used=sum(n)),by=.(name,unit,genotype,version)]
summary[numbers,on=.(name,version),n_q30:=i.n_q30]
summary[,unique_frac:=n_used/n_q30]
x[,version:=unname(labels[version])]
summary[,version:=unname(labels[version])]
normal <- x[cls!="unreadable"]
normal[,`:=`(category=ifelse(cls %in% c("quiet_inter","quiet_genic"),"quiet",cls))]
totals <- normal[,.(n=sum(n)),by=.(version,unit,genotype,category)]
totals[,signal:=log2(n/sum(n)),by=.(version,unit,genotype)]
delta <- totals[,.(effect=signal[genotype=="mut"]-signal[genotype=="ctrl"]),by=.(unit,version,category)]
effects <- dcast(delta,unit+version~category,value.var="effect")
effects[,`:=`(me3_only_minus_quiet=me3_only-quiet,active_minus_quiet=active-quiet)]
ratios <- summary[,.(log2_unique_frac_mut_over_ctrl=log2(unique_frac[genotype=="mut"]/unique_frac[genotype=="ctrl"])),
                  by=.(unit,version)]
effects <- merge(effects,ratios,by=c("unit","version"))
matched <- normal[,match_compartment(.SD,territory)$summary[pc!="mid(q2)"],by=version]
correlations <- effects[,.(me3_shift=mean(me3_only_minus_quiet),active_shift=mean(active_minus_quiet),
        gap_r_me3=if (sd(log2_unique_frac_mut_over_ctrl)>0) cor(log2_unique_frac_mut_over_ctrl,me3_only_minus_quiet) else NA_real_,
        gap_r_active=if (sd(log2_unique_frac_mut_over_ctrl)>0) cor(log2_unique_frac_mut_over_ctrl,active_minus_quiet) else NA_real_),
        by=version]
print(correlations)
write_precise(summary,file.path(out,"ring_retention.tsv"))
write_precise(effects,file.path(out,"ring_units.tsv"))
write_precise(matched,file.path(out,"ring_matched.tsv"))
write_precise(correlations,file.path(out,"ring_correlations.tsv"))
cat("Saved strict and repeated-coordinate comparisons in",out,"\n")
