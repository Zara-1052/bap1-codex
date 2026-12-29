# 91_alignment/paired_reads.R
# Match proper primary mates while preserving the order in which the second
# record arrived in the coordinate-sorted input. This order matters when
# collapsing coordinates before a quality filter.
suppressPackageStartupMessages(library(data.table))
source("shared/formats.R")
source("shared/precision.R")
source("20_fragments/mate_table.R")
setDTthreads(1L)
chrom_names <- paste0("chr",c(1:19,"X","Y","M"))
paired_dir <- Sys.getenv("BAP1_AUDIT_PAIRS",file.path(Sys.getenv("TMPDIR",tempdir()),"audit_pairs"))
paired_path <- function(id) file.path(paired_dir,paste0(id,".parquet"))

# Decode all BAM records. Report the exclusions before filtering. For the
# S48 library the difference between unfiltered and proper pairs is large.
read_records <- function(reader,param) {
    x <- Rsamtools::scanBam(reader,param=param)[[1]]
    if (!length(x$flag)) return(NULL)
    group <- match(levels(x$rname),chrom_names,nomatch=23L)[as.integer(x$rname)]
    aligned <- bitwAnd(x$flag,4L)==0L
    proper <- bitwAnd(x$flag,2L)!=0L
    primary <- bitwAnd(x$flag,2304L)==0L
    first <- bitwAnd(x$flag,64L)!=0L
    same <- as.integer(x$rname)==as.integer(x$mrnm)
    accept <- aligned & proper & primary & !is.na(same) & same
    high <- aligned & primary & x$mapq>=15L
    qc <- c(input=length(aligned),mapped=sum(aligned),unmapped=sum(!aligned),
        primary_mapped=sum(aligned & primary),proper_primary=sum(accept),
        q15_primary=sum(high),q15_proper=sum(high & proper),
        cross_pair=sum(aligned & primary & proper & !accept),
        chr19_secondary=sum(proper & first & !primary & group==19L,na.rm=TRUE))
    active <- data.table(name=x$qname[accept],ch=group[accept],flag=x$flag[accept],
                        pos=x$pos[accept],mate_pos=x$mpos[accept],mq=x$mapq[accept],
                        tlen=x$isize[accept],length=x$qwidth[accept])
    list(records=active,coverage=qc)
}

# Each proper template occurs twice. Do not conflate repeated coordinates
# with a repeated query name. Unmatched first records carry across chunks.
match_records <- function(d) {
    if (!nrow(d)) return(list(pairs=NULL,carry=d))
    initial <- match(d$name,d$name)
    last <- which(initial!=seq_len(nrow(d)))
    first <- initial[last]
    if (anyDuplicated(first)) {
        print(d[first[anyDuplicated(first)]])
        stop("More than two primary records for one query")
    }
    mate1 <- bitwAnd(d$flag[first],64L)>0L
    a <- ifelse(mate1,first,last)
    b <- ifelse(mate1,last,first)
    inconsistent <- bitwAnd(d$flag[a],64L)==0L | bitwAnd(d$flag[b],128L)==0L |
        d$ch[a]!=d$ch[b] | d$pos[a]!=d$mate_pos[b] | d$pos[b]!=d$mate_pos[a] |
        d$tlen[a]!=-d$tlen[b]
    if (any(inconsistent)) {
        i <- which(inconsistent)[1]
        print(d[c(a[i],b[i])])
        stop("Non-reciprocal mates")
    }
    pairs <- data.table(ch=d$ch[a],left=pmin(d$pos[a],d$pos[b])-1L,span=abs(d$tlen[last]),
          mq1=d$mq[a],mq2=d$mq[b],
          dupflag=as.integer(bitwAnd(bitwOr(d$flag[a],d$flag[b]),1024L)!=0L),
          r1fwd=as.integer(bitwAnd(d$flag[a],16L)==0L),
          tlen_pos=as.integer(d$tlen[a]>0L),equal_start=as.integer(d$pos[a]==d$pos[b]),
          width1=d$length[a],width2=d$length[b])
    if (anyNA(pairs) || any(pairs$span>=65535L)) stop("Invalid template length or missing mate field")
    remaining <- rep(TRUE,nrow(d))
    remaining[c(first,last)] <- FALSE
    list(pairs=pairs,carry=d[remaining])
}

# Open only one library per worker. The retained qnames are used for
# grouping, then omitted from the compact genomic table.
decode_library <- function(x,fields,chunk,folder) {
    reader <- Rsamtools::BamFile(x$path,yieldSize=chunk,index=character())
    open(reader)
    on.exit(close(reader))
    param <- Rsamtools::ScanBamParam(what=fields)
    parts <- totals <- list()
    carry <- NULL
    i <- 0L
    repeat {
        record <- read_records(reader,param)
        if (is.null(record)) break
        i <- i+1L
        totals[[i]] <- record$coverage
        joined <- match_records(rbindlist(list(carry,record$records)))
        carry <- joined$carry
        parts[[i]] <- joined$pairs
        if (i%%25L==0L) cat(format(Sys.time()),x$lib,i,"blocks\n")
    }
    if (nrow(carry)) {print(head(carry));stop("Incomplete query names in ",x$lib)}
    all <- rbindlist(parts)
    counts <- as.data.table(as.list(colSums(do.call(rbind,totals))))
    stopifnot(nrow(all)>0L,nrow(all)*2==counts$proper_primary)
    counts[,`:=`(lib=x$lib,bytes=file.size(x$path),pairs=nrow(all),
               auto=sum(all$ch<=19L),duplicates=sum(all$dupflag),
               chr19_pairs=sum(all$ch==19L),chr19_r1_positive=sum(all$ch==19L & all$tlen_pos==1L),
               all_r1_positive=sum(all$ch<=19L & all$tlen_pos==1L),zero_span=sum(all$span==0L))]
    path <- paired_path(x$lib)
    write_fragment_file(all,path)
    counts[,sha256:=digest::digest(file=path,algo="sha256")]
    write_precise(counts,file.path(folder,paste0(x$lib,".tsv")))
    cat(format(Sys.time()),x$lib,nrow(all),"pairs and",counts$unmapped,"unmapped records\n")
    counts
}
