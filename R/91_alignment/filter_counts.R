# 91_alignment/filter_counts.R
# Measurements per fragment and threshold. Section 91c introduces the
# two distinct orders of filtering and duplicate removal on one library.
source("91_alignment/paired_reads.R")
source("22_ubiquitin/bin_annotations.R")

# The chapter 22 labels are inherited before masking the quiet regions.
# Mask every 50 bp bin touched by the Cre or laboratory exclusion BEDs.
# Return one integer per bin encoding class, overlay and quiet-mask status.
read_labels <- function(chr,directory,exclusions) {
    table <- readRDS(file.path(directory,paste0(chr,".rds")))
    eligible <- table$lab %in% 0:1
    masked <- exclusions[chrom==chr]
    for (i in seq_len(nrow(masked))) {
        first <- masked$start[i]%/%bin_bp+1L
        last <- min((masked$end[i]-1L)%/%bin_bp+1L,length(eligible))
        if (last>=first) eligible[first:last] <- FALSE
    }
    as.raw(table$lab+8L*table$ovl+32L*eligible)
}
# Public tables retain the minimum MAPQ only. The emulation assigns it
# to both reads. For lab samples, keep their separate values.
read_fragments <- function(info) {
    if (info$kind=="public") {
        x <- as.data.table(read_parquet(info$path,c("ch","left","span","mapq")))
        setnames(x,"mapq","mq1")
        x[,mq2:=mq1]
    } else {
        path <- paired_path(info$lib)
        x <- as.data.table(read_parquet(path,c("ch","left","span","mq1","mq2")))
    }
    for (v in names(x)) if (!is.integer(x[[v]])) set(x,j=v,value=as.integer(x[[v]]))
    if (anyNA(x) || any(x$left<0L | x$span>=65535L)) stop("Invalid fragment in ",info$lib)
    # Stable within ties. This is important for site counting below.
    setorder(x,ch,left,span)
    x
}

# Class counts keep every read passing the filter. When collapsing, the
# first passing record represents the entire coordinate group.
class_members <- function(mq,coordinate) {
    pass <- function(q) which(mq>=q)
    first <- function(group) group[!duplicated(coordinate[group])]
    list(F0=seq_along(mq),Q10=pass(10L),Q15=pass(15L),Q30=pass(30L),
         D=which(!duplicated(coordinate)),Q10D=first(pass(10L)),
         Q15D=first(pass(15L)),Q30D=first(pass(30L)),
         L30=which(mq<30L),L10=which(mq<10L))
}
# Fixed consensus sites use the first observed coordinate BEFORE applying
# quality thresholds. Library size counts passing reads divided by two.
# Site counts require both mates and an unambiguous fragment assignment.
site_quality <- c(Q0=0L,Q10=10L,Q15=15L,Q30=30L,Q0D=0L,Q15D=15L,Q30D=30L)
site_counts <- function(x,coordinate,panel) {
    first_copy <- !duplicated(coordinate)
    quality <- pmin(x$mq1,x$mq2)
    if (!nrow(panel)) {
        owner <- rep(NA_integer_,nrow(x))
        multiple <- rep(FALSE,nrow(x))
    } else {
        setorder(panel,start0)
        if (is.unsorted(panel$end)) {print(head(panel[diff(c(0,end))<0]));stop("Nested targets")}
        # Half-open fragment [left, left+span). Search only the sites on
        # this chromosome. If it touches two or more sites count neither.
        first <- findInterval(x$left,panel$end)+1L
        last <- findInterval(x$left+x$span-1L,panel$start0)
        owner <- fifelse(first==last,panel$site[first],NA_integer_)
        multiple <- last>first
    }
    settings <- names(site_quality)
    depth <- vector("list",length(settings))
    counts <- data.table(site=panel$site)
    for (i in seq_along(settings)) {
        s <- settings[i]
        q <- site_quality[i]
        include <- if (endsWith(s,"D")) first_copy else rep(TRUE,nrow(x))
        keep <- include & quality>=q
        nreads <- sum(x$mq1>=q & include)+sum(x$mq2>=q & include)
        depth[[i]] <- data.table(setting=s,libsize_reads_div2=nreads/2,pairs_both_pass=sum(keep),
                   pairs_total=nrow(x),outside=sum(keep & is.na(owner) & !multiple),
                   ambiguous=sum(keep & multiple),assigned=sum(keep & !is.na(owner)))
        set(counts,j=s,value=tabulate(match(owner[keep],panel$site),nbins=nrow(panel)))
    }
    list(counts=counts,depth=rbindlist(depth))
}

# Class and overlay assignments use the midpoint even if a fragment crosses
# an edge. The megabase quiet numerator uses extra exclusions. The readable
# denominator and all-fragment background remain unmasked.
per_chromosome <- function(x,ch,code,panels,bin_counts) {
    mq <- pmin(x$mq1,x$mq2)
    coordinate <- as.numeric(x$left)*65536+x$span
    members <- class_members(mq,coordinate)
    n <- lengths(members)
    autosomal <- ch<=19
    if (autosomal) {
        mid <- x$left+x$span%/%2L
        label <- as.integer(code[pmin(mid%/%bin_bp+1L,length(code))])
        region <- label%%8L
        overlay <- (label%/%8L)%%4L
        quiet <- label>=32L
        mb <- mid%/%1000000L
    }
    cls <- data.table(setting=names(n),n_all_chrom=as.integer(n),n_autosomal=as.integer(n*autosomal))
    if (autosomal) {
        by_class <- vapply(members,function(j) tabulate(region[j]+1L,nbins=8L),integer(8L))
        by_overlay <- vapply(members,function(j) tabulate(overlay[j]+1L,nbins=4L),integer(4L))
        for (i in 1:8) set(cls,j=paste0("n_",class_names[i]),value=by_class[i,])
        for (i in 2:4) set(cls,j=paste0("n_ov_",overlay_names[i]),value=by_overlay[i,])
        bins <- rbindlist(lapply(c("F0","Q10","Q15","Q30","D","Q30D","L30"),function(setting) {
            j <- members[[setting]]
            data.table(setting=setting,chrom=chrom_names[ch],mb=0:(bin_counts-1L),
                quiet=tabulate(mb[j[quiet[j]]]+1L,nbins=bin_counts),
                readable=tabulate(mb[j[region[j]!=7L]]+1L,nbins=bin_counts),
                all=tabulate(mb[j]+1L,nbins=bin_counts))
        }))
    } else {
        bins <- NULL
    }
    # Code 23 pools all unplaced chromosomes. Its sites are excluded from
    # analysis but its reads still enter the laboratory denominator.
    sites <- if (is.null(panels)) NULL else site_counts(x,coordinate,panels[code_chr==ch])
    list(classes=cls,maps=bins,sites=sites)
}

# Pool tabulated counts across chromosomes only after applying both sets
# of rules. Store one file per library so a changed threshold can be tested
# without refitting a model first.
measure_thresholds <- function(info,labels,sites,where) {
    cat(format(Sys.time()),info$lib,"reading fragments\n")
    x <- read_fragments(info)
    q <- pmin(x$mq1,x$mq2)
    auto <- x$ch<=19L
    span <- x$span[auto]
    quality <- q[auto]
    summary <- data.table(lib=info$lib,n_pairs_all_chrom=nrow(x),n_pairs_autosomal=sum(auto),
              frac_mapq_lt10=mean(quality<10),frac_mapq_lt15=mean(quality<15),
              frac_mapq_lt30=mean(quality<30),frac_mapq_eq0=mean(quality==0),
              span_max=max(x$span),frac_span_ge450=mean(span>=450),
              frac_span_lt120=mean(span<120),median_span=median(span))
    histogram <- tabulate(pmin(span%/%10L,60L)+1L,nbins=61L)
    for (i in seq_along(histogram)) set(summary,j=paste0("h",(i-1L)*10L),value=histogram[i])
    block <- NULL
    if (info$mark=="H2AK119ubLate") {
        # Independent chr8 check uses the fragment START. It ignores both
        # masks and divides by all autosomal fragments before pooling.
        low <- q<30L
        inside <- x$ch==8L & x$left>=30000000L & x$left<43000000L
        block <- data.table(lib=info$lib,genotype=info$genotype,date=info$pair,
                 total=nrow(x),total_low=sum(low),block_all=sum(inside),block_low=sum(inside & low),
                 block_high=sum(inside & !low))
    }
    boundary <- findInterval(0:23,x$ch)
    chromosome_counts <- lapply(which(diff(boundary)>0),function(j) {
        data <- x[seq.int(boundary[j]+1L,boundary[j+1L])]
        code <- if (j<=19L) labels[[j]] else NULL
        per_chromosome(data,j,code,sites,(length(code)*bin_bp)%/%1000000L+1L)
    })
    totals <- rbindlist(lapply(chromosome_counts,"[[","classes"),fill=TRUE)
    sum_fields <- setdiff(names(totals),"setting")
    cls <- totals[,lapply(.SD,sum,na.rm=TRUE),by=setting,.SDcols=sum_fields]
    summary[,dup_frac_allmapq:=1-cls[setting=="D",n_autosomal]/sum(auto)]
    maps <- rbindlist(lapply(chromosome_counts,"[[","maps"))
    stopifnot(all(cls$n_autosomal==rowSums(cls[,paste0("n_",class_names),with=FALSE])))
    site_table <- depths <- NULL
    if (!is.null(sites)) {
        site_table <- rbindlist(lapply(chromosome_counts,function(z) z$sites$counts))
        # Public archives are autosomal. The historical model retained
        # chrX as zero before restricting the final comparison to autosomes.
        site_table <- site_table[sites[,.(site)],on="site"]
        setnafill(site_table,fill=0L,cols=names(site_quality))
        setorder(site_table,site)
        depths <- rbindlist(lapply(chromosome_counts,function(z) z$sites$depth))
        depths <- depths[,lapply(.SD,sum),by=setting]
        stopifnot(!anyDuplicated(site_table$site),identical(site_table$site,sites$site),
                  all(depths$pairs_both_pass==depths$outside+depths$ambiguous+depths$assigned))
    }
    result <- list(qc=summary,classes=cls,maps=maps,targets=site_table,depth=depths,block=block)
    saveRDS(result,file.path(where,paste0(info$lib,".rds")))
    cat(format(Sys.time()),info$lib,nrow(x),"pairs\n")
    summary
}
