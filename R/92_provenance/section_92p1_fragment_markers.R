# 92_provenance/section_92p1_fragment_markers.R
# Do the two July controls carry a transgene-associated signal or a Bap1 deletion?
# Unit  one retained autosomal fragment in a named public library
# Inputs  20a public metadata and the 37 regular and eight H3K27me3 archives
# Outputs  92_provenance/tables/markers/{public_fragments,midpoints,overlaps,
#          distribution,windows}.tsv with per-library estimates
# Working directory  research/R. Rscript 92_provenance/section_92p1_fragment_markers.R

source("92_provenance/region_markers.R")
out <- "92_provenance/tables/markers"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
work <- "/data2/codex/work"
folders <- file.path(work,"retained",c("fragments","opus/fragments_me3_adult"))
meta <- fread("20_fragments/tables/public_metadata.tsv",colClasses=list(character="collection_date"))
fai <- fread(file.path(work,"reference_data/mm10.fa.fai"),header=FALSE)
chr6_bp <- fai[V1=="chr6",V2]
focus <- c("H2AK119ubLateCtrl3","H3K27me3LateCtrl2")
guard_bp <- 200000L
paths <- unlist(lapply(folders,function(p) list.files(p,"^[^.]+[.]parquet$",full.names=TRUE)))
samples <- data.table(path=paths,srr=sub("[.]parquet$","",basename(paths)))
samples[meta,on=.(srr=run_accession),
        `:=`(public_name=i.public_name,collection_date=i.collection_date,sex=i.sex)]
stopifnot(!anyNA(samples),!anyDuplicated(samples$srr))
write_precise(sites,file.path(out,"windows.tsv"))
write_precise(samples,file.path(out,"public_fragments.tsv"))
print(samples[public_name %in% focus])

# 92p1.1  Select the marker chromosomes before counting observations -------
# The reader applies only an explicit row predicate on chromosome number.
# Retain all proper fragment records and their quality, including repeats.
pq <- reticulate::import("pyarrow.parquet",convert=FALSE)
read_markers <- function(path) {
    pred <- reticulate::tuple("ch","in",list(6L,14L))
    y <- pq$read_table(path,columns=as.list(c("ch","left","span","mapq")),
                       filters=list(pred),use_threads=FALSE)
    d <- as.data.table(reticulate::py_to_r(y$to_pandas(use_threads=FALSE)))
    stopifnot(all(d$ch %in% c(6L,14L)),all(d$left>=0),all(d$span>0L))
    d[,`:=`(end=left+span,midpoint=left+span%/%2L)]
    d
}

# 92p1.2  Compare a midpoint with a second full-span test -----------------
# The local background omits the central 30 kb. The other reference
# excludes any fragment touching the footprint padded by 200 kb.
# Count Bap1 and the two flanks with both assignment definitions.
count_markers <- function(d) {
    counts <- lapply(seq_len(nrow(sites)),function(i) {
        win <- sites[i]
        hit <- d$ch==if (win$chrom=="chr6") 6L else 14L
        data.table(region=win$region,mid=sum(hit & d$midpoint>=win$start & d$midpoint<win$end),
                   overlap=sum(hit & d$left<win$end & d$end>win$start))
    })
    n <- rbindlist(counts)
    w <- sites[region=="footprint"]
    bg <- d[ch==6L,sum(end<=w$start-guard_bp | left>=w$end+guard_bp)]
    denominator <- chr6_bp-w$bp-2L*guard_bp
    ff <- n[region=="footprint",mid]
    near <- n[startsWith(region,"near_"),sum(mid)]
    overlap <- n[region=="footprint",overlap]
    target <- n[region=="deleted",mid]
    flank <- n[region %in% c("left","right"),sum(mid)]
    data.table(fp=ff,bg=near,ratio=narrow_ratio(ff,near),
       n_deleted=target,n_flanks=flank,deletion=if (flank>0) deletion_ratio(target,flank) else NA_real_,
       fp_overlap=overlap,bg_overlap=bg,overlap_ratio=(overlap/w$bp)/(bg/denominator),
       bap1_del=n[region=="deleted",overlap],bap1_flank=n[region %in% c("left","right"),sum(overlap)])
}

# 92p1.3  Compare all fragments with unique MAPQ-30 coordinates ------------
# Endpoint collapse follows quality filtering and includes chromosome,
# so an equal start on chromosome 14 cannot discard a chromosome 6 read.
rows <- list()
for (i in seq_len(nrow(samples))) {
    info <- samples[i]
    raw <- read_markers(info$path)
    selected <- unique(raw[mapq>=30L],by=c("ch","left","span"))
    values <- rbindlist(list(all=count_markers(raw),q30u=count_markers(selected)),idcol="filter")
    rows[[i]] <- cbind(info[,.(srr,public_name,collection_date,sex)],values)
    cat(format(Sys.time()),info$public_name,nrow(raw),"marker chromosome rows,",nrow(selected),"selected\n")
    invisible(gc(FALSE))
}
totals <- rbindlist(rows)
setorder(totals,public_name,filter)
print(totals[public_name %in% focus,.(public_name,filter,ratio,overlap_ratio,n_deleted,n_flanks,deletion)])
write_precise(totals,file.path(out,"midpoints.tsv"))
targets <- totals[grepl("^(H2AK119ubLate|H3K27me3Late)",public_name)]
targets[,`:=`(assay=sub("(Ctrl|Mut)[0-9]+$","",public_name),
           group=fcase(public_name %in% focus,"flagged",grepl("Ctrl",public_name),"other_ctrl",default="mut"))]
distribution <- targets[,.(n=.N,minimum=min(overlap_ratio),maximum=max(overlap_ratio)),by=.(assay,filter,group)]
print(distribution)
write_precise(targets,file.path(out,"overlaps.tsv"))
write_precise(distribution,file.path(out,"distribution.tsv"))
cat("Saved separate marker definitions for",nrow(samples),"libraries under",out,"\n")
