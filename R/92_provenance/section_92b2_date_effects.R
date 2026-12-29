# 92_provenance/section_92b2_date_effects.R
# Does the change in P12 library depth alter the pattern within individual dates?
# Unit  all adult control H3K27ac sites in a fixed change category
# Inputs  92b P12 molecule counts, full 22d adult counts and collection dates
# Outputs  92_provenance/tables/time/{recounts.rds,totals.tsv,by_date.tsv,
#          library_support.tsv,all_adult_groups.tsv.gz}
# Working directory  research/R. Rscript 92_provenance/section_92b2_date_effects.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/temporal_effects.R")
root <- "22_ubiquitin/tables"
out <- "92_provenance/tables/time"
peaks <- fread(file.path(root,"ac_elements.tsv"))
libraries <- fread(file.path(root,"library_key.tsv"),colClasses=list(character="date"))
meta <- libraries[mark %in% c("ub","ac"),.(name=library,mark,age=stage,genotype,date)]
earlier <- meta[age=="P12",name]
later <- meta[age=="adult"]
adult <- collect_elements(later,peaks,file.path(root,"counts"))
young <- setNames(lapply(file.path(out,"per_library",paste0(earlier,".rds")),readRDS),earlier)
methods <- colnames(young[[1]]$counts)

# 92b2.1  Combine the same adult data with four P12 molecule definitions ---
recounts <- list()
for (version in methods) {
    counts <- vapply(young,function(z) z$counts[peaks$id,version],integer(nrow(peaks)))
    rownames(counts) <- peaks$id
    full <- cbind(adult$counts,counts)[,meta$name]
    totals <- c(setNames(adult$metadata$readable_total,adult$metadata$name),
                vapply(young,function(z) unname(z$totals[version]),0))
    stopifnot(identical(dimnames(full),list(peaks$id,meta$name)),!anyNA(full),all(totals>0))
    lib <- copy(meta)
    lib[,readable_total:=totals[name]]
    recounts[[version]] <- list(counts=full,metadata=lib)
}
saveRDS(recounts,file.path(out,"recounts.rds"))
totals <- rbindlist(lapply(recounts,"[[","metadata"),idcol="version")
write_precise(totals,file.path(out,"totals.tsv"))
support <- dcast(totals[age=="P12"],name~version,value.var="readable_total")
support[,`:=`(ratio=half/left_mate,full_over_half_readable=pair_min/half,
      full_over_half_peaksum=colSums(recounts$pair_min$counts[,name])/colSums(recounts$half$counts[,name]))]
print(support)
write_precise(support,file.path(out,"library_support.tsv"))

# 92b2.2  Select on all adult data only for this date-specific display -----
# The date-specific adult effects reuse the selecting observations. For
# withheld evaluation use the separate splits in 92c.
ub <- select_libraries(meta,"ub","adult")
ac <- select_libraries(meta,"ac","adult")
eligible <- rowSums(adult$counts[,ub])>=60L & rowSums(adult$counts[,ac])>=60L
cpm <- sweep(adult$counts+.5,2,adult$metadata$readable_total,"/")*1e6
effects <- data.table(id=peaks$id,eligible,
            adult_ub=genotype_effect(cpm,meta,ub),adult_ac=genotype_effect(cpm,meta,ac))
effects[,group:=element_groups(adult_ub,adult_ac,eligible)]
effects[group=="canonical_ubUp_acDown",group:="canonical"]
write_precise(effects,file.path(out,"all_adult_groups.tsv.gz"))
print(effects[, .N,by=group])

# 92b2.3  Give each member library equal weight on the CPM scale ------------
labels <- c("canonical","ubUp_acFlat","acDown_ubFlat","neither")
by_date <- function(recount) {
    lib <- recount$metadata
    cpm <- sweep(recount$counts+.5,2,lib$readable_total,"/")*1e6
    lib[,{
        stopifnot(all(c("ctrl","mut") %in% genotype))
        delta <- genotype_effect(cpm,lib,name)
        data.table(group=labels,n=vapply(labels,function(k) sum(effects$group==k),1L),
             effect=vapply(labels,function(k) mean(delta[effects$group==k]),0))
    },by=.(mark,age,date)]
}
result <- rbindlist(lapply(recounts,by_date),idcol="version")
print(result[age=="P12" & group=="canonical"])
write_precise(result,file.path(out,"by_date.tsv"))
cat("Saved count matrices and",nrow(result),"date-specific effects in",out,"\n")
