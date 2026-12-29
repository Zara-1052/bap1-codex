# 31_panels/historical/section_31p1_crosswise_records.R
# What did the earliest structural and chromatin overlap tests count?
# Unit  one directed pair of interval sets and the associated permutation summary
# Inputs  July serialized comparisons, 65s earlier records and 31b mask
# Outputs  31_panels/historical/crosswise/{panels.rds,recorded.tsv,versions.tsv,
#          direct_counts.tsv,space_size.tsv}
# Working directory  research/R. Rscript 31_panels/historical/section_31p1_crosswise_records.R
# Historical comparison. Use the tested sets and definitions in 31a–d for the later figures.

source("31_panels/historical/crosswise_inputs.R")
suppressPackageStartupMessages(library(regioneReloaded))
sources <- c(July6="260706_HiC",July7="260707_HiC_cmpt",
             July14C="260714_Epi_in_Cmpt",July14S="260714_Epi_in_Structure")
sets <- readRDS(file.path(rna,"archived_intervals.rds"))
stored <- fread(file.path(rna,"archive_cells.tsv"))
notes <- fread(file.path(rna,"archive_settings.tsv"))[object!="cw_obj"]

# 31p1.1  Separate measured intervals from retained trial moments ----------
# Chapter 65s reads the March, June and September records. March stores
# names and moments but the query argument contains no literal intervals.
panels <- list()
for (key in names(sets)) {
    a <- lapply(sets[[key]],function(d) as.data.table(d)[,..bed_key])
    panels[[key]] <- list(query=a,target=a,self=TRUE)
}
history <- list(old=stored)
settings <- list(old=notes[,.(archive,path,md5,ranFUN,ntimes)])
for (key in names(sources)) {
    id <- sources[[key]]
    path <- file.path(runs,id,paste0(id,"_permtest.rds"))
    capture <- readRDS(path)
    p <- capture@parameters
    a <- read_positions(p$Alist)
    b <- read_positions(p$Blist)
    self <- is.null(b)
    if (self) b <- a
    stopifnot(identical(names(a),names(capture@multiOverlaps)),identical(names(b),capture@multiOverlaps[[1L]]$name))
    panels[[key]] <- list(query=a,target=b,self=self)
    cells <- rbindlist(capture@multiOverlaps,idcol="query")
    history[[key]] <- cells[,.(archive=key,source=query,target=name,n_query=n_regionA,n_target=n_regionB,
          overlaps=n_overlaps,mean=mean_perm_test,sd=sd_perm_test,standardized=z_score,
          normalized=norm_zscore,p=p_value,padj=adj.p_value)]
    settings[[key]] <- data.table(archive=key,path,md5=unname(tools::md5sum(path)),ranFUN=p$ranFUN,ntimes=p$ntimes)
}
versions <- rbindlist(settings)
recorded <- rbindlist(history)
print(versions[,.(archive,ranFUN,ntimes)])
print(recorded[,.(pairs=.N,permuted=uniqueN(source),targets=uniqueN(target)),by=archive])
write_precise(versions,file.path(out,"versions.tsv"))
write_precise(recorded,file.path(out,"recorded.tsv"))

# 31p1.2  Count every overlap in each direction --------------------------
# The interactive runner passed numOverlaps without count.once=TRUE.
# A query overlapping two features contributes two hits to its cell.
# Count once too so the reader can see where the two measures diverge.
counts <- support <- list()
for (key in names(panels)) {
    design <- panels[[key]]
    if (!length(design$query)) next
    joined <- if (design$self) design$query else c(design$query,design$target)
    union <- merge_bed(rbindlist(joined))
    q_union <- merge_bed(rbindlist(design$query))
    panels[[key]]$union <- union
    panels[[key]]$query_union <- q_union
    for (which in c("all","queries","genome")) {
        space <- switch(which,all=union,queries=q_union,genome=NULL)
        support[[length(support)+1L]] <- cbind(data.table(archive=key,space=which),
                                                space_summary(design$query,space))
    }
    if (!key %in% names(sources)) next
    target <- lapply(design$target,as_ranges)
    for (name in names(design$query)) {
        query <- as_ranges(design$query[[name]])
        matrix <- lapply(target,function(register) as.integer(GenomicRanges::countOverlaps(query,register)))
        counts[[length(counts)+1L]] <- data.table(archive=key,source=name,target=names(matrix),
                  n_query=length(query),n_target=lengths(target),overlaps=vapply(matrix,sum,0),
                  once=vapply(matrix,function(x) sum(x>0),0))
    }
}
direct <- rbindlist(counts)
other <- fread(file.path(rna,"earlier_recount.tsv"))[origin=="stored"]
print(direct[,.(comparisons=.N,multiple=sum(overlaps!=once)),by=archive])
print(other[,.(comparisons=.N),by=archive])
write_precise(direct,file.path(out,"direct_counts.tsv"))
write_precise(rbindlist(support),file.path(out,"space_size.tsv"))
saveRDS(panels,file.path(out,"panels.rds"))
cat("Saved July measurements and the preserved earlier input sets in",out,"\n")
