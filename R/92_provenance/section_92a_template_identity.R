# 92_provenance/section_92a_template_identity.R
# Which proper pairs disappeared when the input was restricted to positive TLEN?
# Unit  one autosomal template identified by chromosome, left coordinate and span
# Inputs  91b ordered mate tables, original half-pair and corrected releases,
#         independent paired alignments and 22d labels
# Outputs  92_provenance/tables/templates/ with duplicate-aware validation
# Working directory  research/R. Rscript 92_provenance/section_92a_template_identity.R
# EC2. Use the same BAP1_AUDIT_PAIRS as in 91b.

source("91_alignment/paired_reads.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
out <- "92_provenance/tables/templates"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
registry <- fread("91_alignment/tables/alignments.tsv")[!is.na(opus)]
focus <- Sys.getenv("AUDIT_VALIDATION_IDS","")
old <- file.path(work,"retained/opus/fragments_halfpair_superseded")
revised <- file.path(work,"retained/opus/fragments")
stopifnot(nrow(registry)==32L,!anyDuplicated(registry$opus))

# 92a.1  Distinguish three read-selection rules ----------------------------
# A primary read 1 with a proper mate already represents its pair. Asking
# for positive TLEN as well selects which side carried read 1. Forward
# strand and positive TLEN need not select the same coordinate multiset.
registry[,route:=fcase(mark=="H3K27ac","astra_original_pairs",mark=="H2AK119ub_P12",
                    "other_assays_pairs",default="polycomb_pairs")]
registry[,source_dir:=fcase(mark=="H3K27ac","retained/fragments/original",
           mark=="H2AK119ub_P12","scratch/opus/other_assays/fragments",default="retained/polycomb/bam_fragments")]
registry[,reference:=file.path(work,source_dir,paste0(sample,".parquet"))]
registry[,`:=`(positive=file.path(old,paste0(opus,".parquet")),fixed=file.path(revised,paste0(opus,".parquet")))]
print(registry[, .N,by=.(mark,route)])
if (!all(file.exists(registry$reference))) {
    print(registry[!file.exists(reference)])
    stop("Missing independent reference")
}
write_precise(registry,file.path(out,"sources.tsv"))

# Use exactly representable integers below 2^49. The left coordinate
# occupies 28 bits. Span is strictly less than 65536. A sorted key
# retains every duplicate, unlike a set-membership comparison alone.
coordinate_key <- function(x) {
    stopifnot(all(x$ch %in% 1:19),all(x$left>=0 & x$left<2^28),all(x$span>0 & x$span<65536))
    x$ch*2^44+x$left*2^16+x$span
}
read_copy <- function(p) {
    x <- as.data.table(read_parquet(p))
    for (field in names(x)) if (!is.integer(x[[field]])) set(x,j=field,value=as.integer(x[[field]]))
    x
}

# 92a.2  Reconstruct the historical rank-within-tie comparison -------------
# The historical analysis retained the first k records in reference order
# when a coordinate occurred k times in the half-pair archive. It could
# not identify particular molecules among tied copies. Check a second
# assignment using the actual sign from 91b as well.
summarize_subset <- function(id,kept,span,quality,forward) {
    rbindlist(lapply(c("kept","dropped"),function(label) {
        use <- if (label=="kept") kept else !kept
        sizes <- span[use]
        data.table(library=id,set=label,n=sum(use),median_span=median(sizes),
                    frac_lt120=mean(sizes<120),frac_120_250=mean(sizes>=120 & sizes<250),
                    frac_ge250=mean(sizes>=250),frac_q30=mean(quality[use]>=30),frac_fwd_r1=mean(forward[use]))
    }))
}
assignment_check <- function(id,reference,positive,actual) {
    full <- coordinate_key(reference)
    subset <- coordinate_key(positive)
    fwd <- reference$fwd_r1==1L
    old_order <- order(full,method="radix")
    keys <- full[old_order]
    left <- c(1L,which(diff(keys)!=0)+1L)
    group <- cumsum(!duplicated(keys))
    positions <- match(subset,keys[left])
    stopifnot(!anyNA(positions))
    copies <- tabulate(positions,nbins=length(left))
    rank <- seq_along(keys)-left[group]
    keep <- logical(length(keys))
    keep[old_order] <- rank<copies[group]
    stopifnot(sum(keep)==nrow(positive))
    historical <- summarize_subset(id,keep,reference$span,reference$mapq,reference$fwd_r1)
    observed <- summarize_subset(id,actual$tlen_pos==1L,actual$span,pmin(actual$mq1,actual$mq2),actual$r1fwd)
    same <- length(subset)==sum(fwd) && identical(sort(subset,method="radix"),sort(full[fwd],method="radix"))
    agreement <- data.table(library=id,astra_all_pairs=nrow(reference),astra_fwd_r1=sum(fwd),
                 opus_rows=nrow(positive),opus_over_astra=nrow(positive)/nrow(reference),
                 opus_equals_astra_fwd_r1_multiset=same,opus_q30=sum(positive$mapq>=30L),
                 astra_fwd_r1_q30_pairmin=sum(reference$mapq[fwd]>=30L),astra_rows=nrow(reference),
                 opus_frac_of_astra=nrow(positive)/nrow(reference),opus_keys_in_astra=mean(!is.na(positions)),
                 opus_keys_in_astra_fwd_r1=mean(subset %in% full[fwd]))
    list(measured=observed,ranked=historical,agreement=agreement)
}

# 92a.3  Compare each coordinate and its mapping quality, retaining ties ----
# The reference paired route uses min(MAPQ1, MAPQ2). The corrected
# historical route changes only the TLEN sign filter and retains MAPQ1.
# Compare complete sorted tuples in both orientations.
match_release <- function(a,b,fields,id) {
    setorderv(a,fields)
    setorderv(b,fields)
    if (nrow(a)!=nrow(b)) stop(id," rows ",nrow(a)," vs ",nrow(b))
    for (v in fields) {
        wrong <- which(a[[v]]!=b[[v]])
        if (length(wrong)) {
            print(a[wrong[1]])
            print(b[wrong[1]])
            stop(id," first difference at ",v)
        }
    }
    data.table(source=id,n=nrow(a),fields=paste(fields,collapse=","),
               sha256=digest::digest(as.list(a[,..fields]),algo="sha256"))
}
check_library <- function(info) {
    id <- info$opus
    columns <- c("ch","left","span","mq1","mq2","r1fwd","tlen_pos")
    actual <- as.data.table(read_parquet(paired_path(info$lib),columns))[ch<=19L & span>0]
    fixed <- read_copy(info$fixed)
    positive <- read_copy(info$positive)
    reference <- read_copy(info$reference)
    # Compare unordered copies to preserve the reference order for 92a.2.
    fields <- c("ch","left","span","mapq")
    a <- actual[,.(ch,left,span,mapq=mq1,tlen_pos)]
    full_match <- match_release(a,fixed,c(fields,"tlen_pos"),"fixed")
    old_match <- match_release(a[tlen_pos==1L],positive,fields,"positive")
    r <- actual[,.(ch,left,span,mapq=pmin(mq1,mq2),fwd_r1=r1fwd)]
    match_pairs <- match_release(r,copy(reference),c(fields,"fwd_r1"),"paired")
    x <- actual[,.(library=id,reference=info$reference,route=info$route,
         fixed_rows=.N,ref_rows=nrow(reference),multiset_equal=TRUE,
         fixed_q30=sum(mq1>=30L),ref_q30_pairmin=sum(reference$mapq>=30L),
         fixed_keys_in_ref=1)]
    other <- data.table(library=id,ref=info$reference,opus_chr19=sum(positive$ch==19L),
                 ref_chr19=sum(reference$ch==19L),opus_rows=nrow(positive),ref_rows=nrow(reference))
    other[,`:=`(frac_chr19=opus_chr19/ref_chr19,frac_all=opus_rows/ref_rows)]
    records <- list(all=x,chr19=other,checks=rbind(full_match,old_match,match_pairs))
    if (info$mark=="H3K27ac") records <- c(records,assignment_check(id,reference,positive,actual))
    cat(format(Sys.time()),id,nrow(actual),"pairs",nrow(positive),"positive-TLEN records\n")
    saveRDS(records,file.path(out,paste0(id,".rds")))
    x
}
if (nzchar(focus)) {
    choose <- strsplit(focus,",",fixed=TRUE)[[1]]
    stopifnot(all(choose %in% registry$opus))
    registry <- registry[match(choose,opus)]
}
for (i in seq_len(nrow(registry))) {
    cat(format(Sys.time()),"comparing",registry$opus[i],"\n")
    result <- check_library(registry[i])
    print(result[,.(library,fixed_rows,fixed_q30,ref_q30_pairmin)])
    invisible(gc(FALSE))
}
cat("Saved",nrow(registry),"complete library comparisons in",out,"\n")
