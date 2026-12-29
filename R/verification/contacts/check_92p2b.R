# Rscript verification/contacts/check_92p2b.R
# Integer overlap checks only. The log supplies five counts without a
# command. Locate every possible contiguous interval, including those
# where several boundary positions give exactly the same five counts.
source("verification/contacts/compare.R")
base <- "92_provenance/tables/markers"
prefix <- fread(file.path(base,"read_boundaries.tsv.gz"))
d <- fread(file.path(base,"interval_counts.tsv"))
files <- fread(file.path(base,"bam_files.tsv"))[
    assay=="H2AZ" & genotype=="ctrl" & indexed==TRUE &
    basename(dirname(path))=="H2AZ_ctrl_late_sorted"]
samtools <- "/data2/codex/work/environments/mariner_env/bin/samtools"
source_log <- "../reviews/opus_audit/provenance/logs/h2az_ctrl5_bap1_check.log"
lines <- readLines(source_log)
target <- as.integer(sub("^.* gene_body_promoter_q30=","",lines))
stopifnot(identical(sub(" .*","",lines),paste0("ctrl_",1:5)),!anyNA(target))

# 1. Test the prefix counting convention independently at each reported
# and example region, converting to one-based inclusive samtools syntax.
count <- function(where,policy,replicate) {
  path <- files$path[match(replicate,files$replicate)]
  args <- c("view","-c","-q","30",if(policy=="proper") c("-f","2"),path,where)
  value <- system2(samtools,shQuote(args),stdout=TRUE)
  stopifnot(is.null(attr(value,"status")),length(value)==1L)
  as.integer(value)
}
where <- sprintf("%s:%d-%d",d$chrom,d$start+1L,d$end)
counts <- unname(mapply(count,where,d$policy,d$replicate))
checks <- list(examples=check_columns(d,data.table(records=counts),"samtools named regions"))
write_precise(d[,.(policy,replicate,region,start,end,records,samtools=counts)],
              "verification/contacts/92p2b_direct.tsv")

# 2. Compress runs of consecutive endpoints where none of the five
# counts changes. Each compatible pair of runs defines all [a,b) for
# the corresponding start and end ranges, subject only to a < b.
columns <- paste0("n",1:5)
panel <- function(x,variable) {
    z <- dcast(x,edge~replicate,value.var=variable)
    setnames(z,as.character(1:5),columns)
    stopifnot(all(diff(z$edge)==1L))
    z[,.(first=min(edge),last=max(edge)),by=columns]
}
counts_by_policy <- solutions <- list()
for(rule in c("all","proper")) {
    z <- prefix[policy==rule]
    a <- panel(z,"ended")
    b <- panel(z,"started")
    for(i in seq_along(columns)) set(a,j=columns[i],value=a[[columns[i]]]+target[i])
    matches <- merge(a,b,by=columns,suffixes=c("_start","_end"))
    matches <- matches[first_start<last_end]
    windows <- function(x,y,p,q) {
        i <- seq.int(x,y)
        sum(pmax(0L,q-pmax(i,p-1L)))
    }
    width <- as.numeric(diff(range(z$edge)))
    if(nrow(matches)) {
        matches[,policy:=rule]
        matches[,intervals:=mapply(windows,first_start,last_start,first_end,last_end)]
        solutions[[rule]] <- matches[,.(policy,first_start,last_start,first_end,last_end,intervals)]
    }
    counts_by_policy[[rule]] <- data.table(policy=rule,from=min(z$edge),to=max(z$edge),
            all_intervals=width*(width+1)/2,classes=nrow(matches),
            compatible=if(nrow(matches)) sum(matches$intervals) else 0)
}
summary <- rbindlist(counts_by_policy)
print(summary)
write_precise(summary,"verification/contacts/92p2b_compatible.tsv")
if(length(solutions)) {
    candidates <- rbindlist(solutions)
    print(head(candidates))
    # Confirm one representative per class by direct read overlap.
    raw <- fread(file.path(base,"local_alignments.tsv.gz"))[high_quality==TRUE]
    locus <- fread("03_regions/tables/genes.tsv.gz")[name=="Bap1"]
    stopifnot(nrow(locus)==1L,locus$strand=="+")
    raw[,read_index:=seq_len(.N),by=replicate]
    candidates[,block:=seq_len(.N),by=policy]
    candidates[,includes_tss_possible:=first_start<=locus$tss & last_end>locus$tss]
    candidates[,start_from_gene_end_min:=first_start-locus$end]
    candidates[,start_from_gene_end_max:=last_start-locus$end]
    candidates[,end_from_gene_end_min:=first_end-locus$end]
    candidates[,end_from_gene_end_max:=last_end-locus$end]
    memberships <- direct <- list()
    for(j in seq_len(nrow(candidates))) {
        r <- candidates[j]
        hit <- raw[start < r$last_end & end > r$first_start & (r$policy=="all" | proper==TRUE)]
        stopifnot(identical(tabulate(hit$replicate,5L),target))
        memberships[[j]] <- hit[,.(policy=r$policy,block=r$block,replicate,read_index,start,end)]
        stopifnot(r$last_start<r$first_end)
        edges <- data.table(from=c(r$first_start,r$last_start),to=c(r$last_end,r$first_end))
        for(k in seq_len(nrow(edges))) {
            where <- sprintf("chr14:%d-%d",edges$from[k]+1L,edges$to[k])
            n <- vapply(1:5,function(i) count(where,r$policy,i),integer(1))
            key <- paste(j,k)
            direct[[key]] <- data.table(policy=r$policy,block=r$block,
                query=where,replicate=1:5,count=n,reported=target)
        }
    }
    independent <- rbindlist(direct)
    checks$edges <- check_columns(independent,
        data.table(count=independent$reported),"samtools at interval class extremes")
    write_precise(independent,"verification/contacts/92p2b_edges.tsv")
    members <- rbindlist(memberships)
    common <- members[,.(classes=.N),by=.(policy,replicate,read_index)]
    print(common[policy=="all",.N,by=.(replicate,classes)])
    write_precise(members,"verification/contacts/92p2b_membership.tsv")
    write_precise(candidates,"verification/contacts/92p2b_candidates.tsv")
}
write_comparisons(checks,"92p2b.tsv")
