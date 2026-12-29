# Rscript verification/contacts/check_92o6.R
# Independent test of the adult 91c correction. Only a fragment ending
# at a one-based workbook start can gain an overlap. Use range matching
# on these records, reclassifying ambiguous owners after conversion.
source("verification/contacts/compare.R")
source("shared/formats.R")
source("shared/intervals.R")
p <- "91_alignment/tables"
q <- "92_provenance/tables/overlay/alignment"
decisions <- "92_provenance/tables/overlay/consequences"
panel <- "adultub_fullpeak"
before <- readRDS(file.path(p,"matrices/adultub_fullpeak.rds"))
after <- readRDS(file.path(q,"matrices/adultub_fullpeak.rds"))
old <- fread(file.path(p,"sites/adultub_fullpeak.tsv.gz"))
new <- fread(file.path(q,"sites/adultub_fullpeak.tsv.gz"))
sam <- fread(file.path(p,"libraries.tsv"))
checks <- list()
stopifnot(identical(old$site,new$site),all(old$start0==new$start0+1L))
old_bed <- old[,.(chrom,start=start0,end)]
new_bed <- new[,.(chrom,start=start0,end)]
sites <- as.integer(rownames(before$counts$Q0))
stopifnot(identical(dimnames(before$counts$Q0),dimnames(after$counts$Q0)),all(old$site==sites))
stage <- names(before$counts)
lookup <- match(sam$lib,colnames(before$counts$Q0))
sam <- sam[!is.na(lookup)]
stopifnot(nrow(sam)==12L)
make_owners <- function(x,panel) {
    hit <- GenomicRanges::findOverlaps(as_bed_ranges(x),as_bed_ranges(panel),ignore.strand=TRUE)
    k <- S4Vectors::queryHits(hit)
    s <- S4Vectors::subjectHits(hit)
    keep <- !duplicated(k) & !duplicated(k,fromLast=TRUE)
    owner <- integer(nrow(x))
    owner[k[keep]] <- s[keep]
    owner
}
adjacent <- lapply(seq_len(19),function(j) old[chrom==paste0("chr",j),start0])
items <- list()
for (i in seq_len(nrow(sam))) {
    lib <- sam$lib[i]
    cat(format(Sys.time()),lib,"testing affected endpoint assignments\n")
    d <- as.data.table(read_parquet(sam$path[i],c("ch","left","span","mapq")))
    # Select by right edge; tied coordinate duplicates necessarily
    # have the same right edge and are selected or omitted as a group.
    affected <- d[,(list(left=left[(left+span) %in% adjacent[[.BY$ch]]],
                  span=span[(left+span) %in% adjacent[[.BY$ch]]],
                  mapq=mapq[(left+span) %in% adjacent[[.BY$ch]]])),by=ch]
    affected[,first:=!duplicated(affected,by=c("ch","left","span"))]
    fragments <- affected[,.(chrom=paste0("chr",ch),start=left,end=left+span)]
    previous <- make_owners(fragments,old_bed)
    current <- make_owners(fragments,new_bed)
    changes <- rbindlist(lapply(stage,function(rule) {
        threshold <- as.integer(gsub("[^0-9]","",rule))
        pass <- affected$mapq>=threshold & (affected$first | !endsWith(rule,"D"))
        predicted <- tabulate(current[pass],nrow(old))-tabulate(previous[pass],nrow(old))
        observed <- after$counts[[rule]][,lib]-before$counts[[rule]][,lib]
        if (!all(observed==predicted)) {
            j <- which(observed!=predicted)[1L]
            print(old[j]); print(c(previous=observed[j],recount=predicted[j]))
        }
        data.table(lib,rule,sites=nrow(old),eligible=sum(pass),affected=sum(observed!=0),
                   failures=sum(observed!=predicted))
    }))
    items[[i]] <- changes
    rm(d)
    invisible(gc(FALSE))
}
counts <- rbindlist(items)
write_precise(counts,"verification/contacts/92o6_endpoints.tsv")
stopifnot(sum(counts$failures)==0)
# The library offsets and every non-overlay classification must stay fixed.
key <- c("run","column","setting")
checks$offsets <- check_columns(after$depths,before$depths,"unchanged normalization",keys=key,
                               fields=c("libsize_reads_div2","pairs_both_pass","pairs_total","condition","pair"))
d <- fread(file.path(p,"class_counts.tsv"))
e <- fread(file.path(q,"class_counts.tsv"))
checks$classes <- check_columns(e,d,"75 libraries and ten filters",keys=c("lib","setting"),
              fields=setdiff(names(d),c("n_ov_up","n_ov_invariant","n_ov_down")))
checks$quiet <- check_columns(fread(file.path(q,"megabase_ub_filters.tsv")),
         fread(file.path(p,"megabase_ub_filters.tsv")),"fixed megabase response")
a <- fread(file.path(decisions,"filter_sites.tsv.gz"))
calls <- a[,.(previous=sum(q_old<.05),revised=sum(q_new<.05),gains=sum(q_new<.05 & q_old>=.05),
            losses=sum(q_new>=.05 & q_old<.05),reversals=sum(q_new<.05 & q_old<.05 & lfc_old*lfc_new<0)),by=setting]
checks$decisions <- check_columns(fread(file.path(decisions,"filter_calls.tsv")),calls,"q cutoff decisions",keys="setting")
checks$display <- check_columns(fread(file.path(q,"calls/adultub_fullpeak.tsv")),
               calls[,.(setting,n_calls_autosomal=revised)],"corrected test summary",keys="setting")
for (id in stage) {
    old_fit <- readRDS(file.path(p,"fits",paste0(panel,"_",id,".rds")))
    new_fit <- readRDS(file.path(q,"fits",paste0(panel,"_",id,".rds")))
    checks[[id]] <- check_columns(new_fit$design,old_fit$design,paste(id,"identical design and size factors"),keys="column")
}
write_comparisons(checks,"92o6.tsv")
