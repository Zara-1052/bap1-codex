# 92_provenance/section_92o3b_overlay_counts.R
# Which observed molecules move between call labels after shifting the BED origin?
# Unit  one autosomal fragment, class and overlay within an assay and counting rule
# Inputs  92o3 corrected bin and segment labels, 22d registry and annotation, 91b
#         matched BAM mates, public and remapped adult fragment archives
# Outputs  92_provenance/tables/overlay/counts/ and historical/segments/ per library
# Working directory  research/R. Rscript 92_provenance/section_92o3b_overlay_counts.R

source("91_alignment/paired_reads.R")
source("22_ubiquitin/bin_annotations.R")
source("22_ubiquitin/library_counts.R")
root <- "22_ubiquitin/tables"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
out <- "92_provenance/tables/overlay"
for (folder in c("counts","historical/segments","counts/full_reference"))
    dir.create(file.path(out,folder),recursive=TRUE,showWarnings=FALSE)
samples <- fread(file.path(root,"library_key.tsv"),colClasses=list(character=c("date","unit")))
alignments <- fread("91_alignment/tables/alignments.tsv")
edges <- fread(file.path(out,"coordinate_shift.tsv.gz"))
group <- Sys.getenv("AUDIT_OVERLAY_GROUP","all")
focus <- Sys.getenv("AUDIT_OVERLAY_IDS","")

# 92o3b.1  Preserve each measurement's definitions -----------------------
# The 22d lab calculation uses read 1. The companion two-mate 25b
# comparison uses the lower mate MAPQ. Keep earlier positive-TLEN,
# forward and reverse subsets distinct and collapse each independently.
samples[alignments,on=.(library=sample),id:=i.lib]
remap <- samples[stage=="adult" & mark=="ub"]
remap <- remap[file.exists(file.path(work,"retained/masking/fragments",paste0(srr,".parquet")))]
remap[,input:="remapped"]
jobs <- rbind(samples,remap)
jobs[,key:=paste0(ifelse(input=="remapped","full_",""),library)]
jobs[,subset:=ifelse(input=="lab_bam","bam","public")]
stopifnot(!anyDuplicated(jobs$key),!anyNA(jobs[input=="lab_bam",id]))
if (group!="all") jobs <- jobs[subset==group]
if (nzchar(focus)) {
    wanted <- strsplit(focus,",",fixed=TRUE)[[1L]]
    stopifnot(all(wanted %in% jobs$key))
    jobs <- jobs[match(wanted,key)]
}
stopifnot(nrow(jobs)>0L)
print(jobs[,.N,by=.(input,stage,mark)])

# Codes are one-based for tabulate(). Recompute both release totals
# before examining any effect. The original and new segment identifiers
# cannot be joined by number after a boundary changes.
labels <- setNames(lapply(mouse_autosomes,function(chr) {
    x <- readRDS(file.path(out,"labels",paste0(chr,".rds")))
    seg <- x$segment
    first <- min(seg[seg>=0])
    moving <- edges[chrom==chr & cls %in% c("up","down")]
    list(previous=x$lab*4L+x$historical+1L,current=x$lab*4L+x$ovl+1L,
         seg=seg-first+1L,n_segments=max(seg)-first+1L,
         candidate_bp=moving$corrected_start,candidate_bins=moving[changed==TRUE,corrected_bin+1L])
}),mouse_autosomes)
# Only adult public H2AK119ub needs the 22j alternative distance codes.
if (any(jobs$stage=="adult" & jobs$mark=="ub")) {
    for (chr in mouse_autosomes) {
        x <- readRDS(file.path(out,"labels",paste0(chr,".rds")))
        extra <- readRDS(file.path(root,"labels",paste0(chr,"_extra.rds")))
        labels[[chr]]$main <- x$lab+8L*(x$ovl+4L*(extra$dac+12L*(extra$tierN+6L*extra$tierT)))
        labels[[chr]]$flank <- x$lab2k+8L*x$lab20k
        labels[[chr]]$fullx <- x$full+8L*x$lab
    }
}

# 92o3b.2  Follow one chromosome through each filter ----------------------
# MAPQ precedes duplicate removal. Identical endpoint groups cannot span
# chromosomes. Sorting by left, span and quality selects the best quality
# for the expanded filter comparisons in the adult public assay.
measure_chromosome <- function(x,ann,local,segment_needed,expanded) {
    if (expanded) setorder(x,left,span,mapq)
    stopifnot(all(x$span>0L & x$span<65536L))
    midpoint <- x$left+x$span%/%2L
    bin <- midpoint%/%50L+1L
    stopifnot(all(bin<=length(ann$current)))
    key <- as.numeric(x$left)*65536+x$span
    pass <- if (local) {
        pair <- pmin(x$mq1,x$mq2)>=30L
        read1 <- x$mq1>=30L
        list(full=pair,read1=read1,historical=read1 & x$tlen_pos==1L,
             forward=pair & x$r1fwd==1L,reverse=pair & x$r1fwd==0L)
    } else list(full=x$mapq>=30L)
    segments <- totals <- list()
    for (rule in names(pass)) {
        raw <- which(pass[[rule]])
        retained <- raw[!duplicated(key[raw])]
        original <- ann$previous[bin[raw]]
        current <- ann$current[bin[raw]]
        old <- ann$previous[bin[retained]]
        new <- ann$current[bin[retained]]
        totals[[rule]] <- data.table(code=0:31,original=tabulate(old,32L),current=tabulate(new,32L),
                raw_original=tabulate(original,32L),raw_current=tabulate(current,32L))
        if (segment_needed && rule %in% (if (local) c("read1","historical") else "full")) {
            ids <- ann$seg[bin[retained]]
            segments[[rule]] <- tabulate(ids,nbins=ann$n_segments)
            stopifnot(sum(segments[[rule]])==sum(new<=28L))
        }
    }
    variants <- changes <- NULL
    if (expanded) {
        filters <- quality_filters(x,extended=TRUE)
        variants <- filter_counts(filters,bin,ann)
        # The exact-geometry variants in 22n can gain a single base even
        # when the grid assignment did not change. Retain observed centers
        # at affected bases or in the newly reached first 50 bp bins.
        affected <- filters$q30_dedup & (midpoint %in% ann$candidate_bp | bin %in% ann$candidate_bins)
        changes <- data.table(position=midpoint[affected])[,.(n=.N),by=position]
    }
    list(totals=rbindlist(totals,idcol="version"),segments=segments,
         sensitivity=variants,edges=changes)
}

# 92o3b.3  Update the per-library class and segment outputs ----------------
count_library <- function(info) {
    local <- info$input=="lab_bam"
    expanded <- info$mark=="ub" && info$stage=="adult"
    segment_needed <- !info$mark %in% c("ring1b","me1") && info$input!="remapped"
    if (local) {
        fields <- c("ch","left","span","mq1","mq2","tlen_pos","r1fwd")
        d <- as.data.table(read_parquet(paired_path(info$id),fields))[ch<=19L & span>0L]
    } else {
        branch <- switch(info$input,public="fragments",public_me3="opus/fragments_me3_adult",
                          remapped="masking/fragments")
        file <- file.path(work,"retained",branch,paste0(info$srr,".parquet"))
        d <- as.data.table(read_parquet(file,c("ch","left","span","mapq")))
        stopifnot(all(d$ch %in% 1:19))
    }
    groups <- split(seq_len(nrow(d)),d$ch)
    result <- setNames(lapply(1:19,function(j) {
       measure_chromosome(d[groups[[as.character(j)]]],labels[[j]],local,segment_needed,expanded)
    }),mouse_autosomes)
    chrom <- rbindlist(lapply(result,"[[","totals"),idcol="chrom")
    measured <- chrom[,lapply(.SD,sum),by=.(version,code),
                  .SDcols=c("original","current","raw_original","raw_current")]
    primary <- if (local) "read1" else "full"
    main <- measured[version==primary][order(code)]
    cells <- as.integer(main$current)
    metrics <- c(list(n_all=nrow(d),n_q30=sum(main$raw_current),n_unique=sum(cells),
                   readable_total=sum(cells[1:28])),summarize_cells(cells),
                   summarize_cells(main$raw_current,TRUE))
    counts <- as.data.table(metrics)
    segment_counts <- NULL
    if (segment_needed) {
        extract <- function(version) unlist(lapply(result,function(r) r$segments[[version]]),use.names=FALSE)
        segment_counts <- extract(primary)
        stopifnot(length(segment_counts)==sum(vapply(labels,"[[",integer(1),"n_segments")),
                  sum(segment_counts)==counts$readable_total)
        if (local) saveRDS(extract("historical"),file.path(out,"historical/segments",paste0(info$library,".rds")))
    }
    sensitivity <- exact <- NULL
    if (expanded) {
        sensitivity <- rbindlist(lapply(result,"[[","sensitivity"))[,.(count=sum(count)),by=.(variant,scheme,code)]
        exact <- rbindlist(lapply(result,"[[","edges"),idcol="chrom")
    }
    list(counts=counts,cells=cells,segment_counts=segment_counts,
         chromosomes=chrom,versions=measured,sensitivity=sensitivity,edges=exact)
}
for (i in seq_len(nrow(jobs))) {
    info <- jobs[i]
    cat(format(Sys.time()),info$key,"\n")
    result <- count_library(info)
    print(result$counts[,.(n_all,n_q30,n_unique,readable_total,n_ov_up,n_ov_down,n_ov_invariant)])
    base <- if (info$input=="remapped") "counts/full_reference" else "counts"
    saveRDS(result,file.path(out,base,paste0(info$library,".rds")))
    invisible(gc(FALSE))
}
cat("Saved",nrow(jobs),"library recounts under",out,"\n")
