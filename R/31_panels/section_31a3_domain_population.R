# 31_panels/section_31a3_domain_population.R
# Which tested domains entered the Figure 1C comparisons?
# Unit  a complete adult domain and its overlap with each changed domain
# Inputs  31a2 domain and PC1 fits for the paper and mariner releases
# Outputs  tables/homer/{domain_pairs,domain_labels,source_changes,source_rows}.tsv[.gz]
# Working directory  research/R. Rscript 31_panels/section_31a3_domain_population.R

source("31_panels/panel_intervals.R")
source("shared/precision.R")
out <- "31_panels/tables/homer"
adult <- readRDS(file.path(out,"paper_adult_IR.rds"))
minimum_change <- .1
maximum_q <- .05
overlap_limit <- .5

# 31a3.1  Keep the domain whole when assessing overlap
# Model estimates refer to the inclusion ratio (IR) for this TAD. Both
# the adjusted P threshold and the absolute effect threshold must hold.
domains <- adult[autosome==TRUE,.(id,chrom,start,end,IR,coefficient,shift,
                                   p=p_print,q=q_print,difference=difference_print)]
domains[,category := fcase(q<maximum_q & difference>=minimum_change,"up",
                            q<maximum_q & difference<= -minimum_change,"down",
                            default="invariant")]
changed <- domains[category!="invariant"]
others <- domains[category=="invariant"]
print(domains[,.N,by=category])

# 31a3.2  Can overlap account for the absent comparison domains?
# The earlier figure does not report all of the autosomal tests. Here we
# reconstruct its population with a rule inferred from the excluded IDs.
# The original code setting a cutoff was not retained. This is a testable
# reconstruction of that set, not a newly chosen default for another study.
h <- findOverlaps(as_ranges(others),as_ranges(changed))
i <- queryHits(h)
j <- subjectHits(h)
pairs <- data.table(comparison_id=others$id[i],changed_id=changed$id[j],
                    comparison_bp=others$end[i]-others$start[i],
                    changed_bp=changed$end[j]-changed$start[j],
                    overlap_bp=pmin(others$end[i],changed$end[j])-pmax(others$start[i],changed$start[j]))
pairs[,comparison_fraction := overlap_bp/comparison_bp]
pairs[,changed_fraction := overlap_bp/changed_bp]
pairs[,reciprocal := pmin(comparison_fraction,changed_fraction)]
pairs[,both_half := reciprocal>=overlap_limit]
stopifnot(all(pairs$overlap_bp>0),all(pairs$reciprocal<=1))
maximum <- pairs[,.(largest_reciprocal=max(reciprocal),changed_neighbors=.N),by=comparison_id]
domains[,largest_reciprocal := maximum[domains,on=.(comparison_id=id),largest_reciprocal]]
domains[,changed_neighbors := maximum[domains,on=.(comparison_id=id),changed_neighbors]]
domains[is.na(changed_neighbors),changed_neighbors:=0L]
domains[,in_figure := category!="invariant" | is.na(largest_reciprocal) | largest_reciprocal<overlap_limit]
print(domains[,.N,by=.(category,in_figure)])
print(domains[changed_neighbors>0,.(smallest=min(largest_reciprocal),largest=max(largest_reciprocal)),by=in_figure])
example <- domains[in_figure==FALSE,id][1L]
print(pairs[comparison_id==example])
write_precise(domains,file.path(out,"domain_labels.tsv"))
write_precise(pairs,file.path(out,"domain_pairs.tsv"))

# 31a3.3  Similar lab filenames can describe different input libraries
# Match the physical rows before checking a P value. The same measurements
# can have different q values if the tested family changed.
versions <- list()
for (age in c("P13","adult")) for (assay in c("PC1","IR")) {
    paper <- readRDS(file.path(out,paste0("paper_",age,"_",assay,".rds")))
    alternative <- readRDS(file.path(out,paste0("mariner_",age,"_",assay,".rds")))
    key <- c("chrom","start","end")
    x <- merge(paper,alternative,by=key,all=TRUE,suffixes=c("_paper","_mariner"))
    fields <- c(paste0("ctrl_M",1:3),paste0("mut_M",1:3))
    differences <- as.matrix(x[,paste0(fields,"_paper"),with=FALSE])-
                   as.matrix(x[,paste0(fields,"_mariner"),with=FALSE])
    x[,max_library_shift := do.call(pmax,as.list(as.data.frame(abs(differences))))]
    x[,population := fcase(is.na(id_paper),"mariner_only",is.na(id_mariner),"paper_only",
                         max_library_shift==0,"same_six",default="changed_measurements")]
    versions[[paste(age,assay)]] <- x[,.(age,assay,chrom,start,end,population,max_library_shift,
                                       q_paper,q_mariner,shift_paper,shift_mariner,call_paper,call_mariner)]
}
entries <- rbindlist(versions)
summary <- entries[,.(n=.N,called_paper=sum(call_paper,na.rm=TRUE),called_mariner=sum(call_mariner,na.rm=TRUE),
             changed_decisions=sum(call_paper!=call_mariner,na.rm=TRUE),
             changed_direction=sum(sign(shift_paper)!=sign(shift_mariner),na.rm=TRUE)),by=.(age,assay,population)]
print(summary)
write_precise(summary,file.path(out,"source_changes.tsv"))
write_precise(entries,file.path(out,"source_rows.tsv.gz"))
cat("Saved individual domain overlaps and source differences in",out,"\n")
