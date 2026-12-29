# Earlier laboratory raw-file operations for 66a0. These require the
# actual CHG and CHH exports. A BigWig cannot restore their coverage.
library(data.table)
source("shared/intervals.R")
chromosome_group <- function(chr) {
    controls <- c("phage_lambda","plasmid_puc19c","phage_T4","phage_Xp12")
    fcase(chr %in% paste0("chr",1:19),"autosomes",chr %in% c("chrX","chrY"),"sex",
          chr %in% controls,chr,default = "other")
}
# In the one-based methylKit file the reverse-strand cytosine lies at
# a forward G. Its following A is a T at the preceding reference base.
is_CA <- function(sequence,base,strand) {
    adjacent <- base + ifelse(strand == "F",1L,-1L)
    use <- which(adjacent >= 1L & adjacent <= length(sequence) & strand %in% c("F","R"))
    result <- logical(length(base))
    if (length(use)) {
        nt <- as.raw(sequence)[adjacent[use]]
        result[use] <- (strand[use] == "F" & nt == as.raw(1L)) | (strand[use] == "R" & nt == as.raw(8L))
    }
    result
}
# Return the fields needed by the two current laboratory assays.
# FreqC is a percentage. Preserve a fractional estimate until the
# subsequent gene aggregator rounds each observation separately.
read_methylkit <- function(lines) {
    d <- fread(text = paste0(paste(lines,collapse = "\n"),"\n"),sep = "\t",header = FALSE,
            select = 2:6,col.names = c("chr","base","strand","coverage","freqC"))
    d[, amount := coverage * freqC / 100]
    d
}
# Aggregate all overlaps. Neither strand nor distance to TSS can decide
# membership. Extra genes remain present with zero counts.
gene_counts <- function(d,genes,context) {
    selected <- d[if (context == "CA") which(is_ca) else seq_len(nrow(d))]
    selected[, protected := round(amount)]
    lambda <- selected[chr == "phage_lambda"]
    spike <- c(nrow(lambda),sum(as.numeric(lambda$coverage)),sum(lambda$protected))
    canonical <- selected[chr %in% paste0("chr",c(1:19,"X","Y"))]
    genomic <- GenomicRanges::GRanges(canonical$chr,IRanges::IRanges(start = canonical$base,width = 1L))
    hits <- GenomicRanges::findOverlaps(genomic,genes,ignore.strand = TRUE)
    index <- S4Vectors::queryHits(hits)
    row <- S4Vectors::subjectHits(hits)
    x <- matrix(0,length(genes),3L,dimnames = list(NULL,c("n_ch_sites","total_coverage","meth_reads")))
    x[,1] <- tabulate(row,length(genes))
    if (length(index)) {
        totals <- rowsum(cbind(as.numeric(canonical$coverage[index]),canonical$protected[index]),row,reorder = FALSE)
        x[as.integer(rownames(totals)),2:3] <- totals
    }
    list(gene = x,spike = spike,canonical = nrow(canonical),sites = nrow(selected))
}
# A full deep file is too large for a single R object. Process bounded
# chunks, including all controls in the per-file summaries. Missing
# reference segments have no recoverable CA call in the original filter.
aggregate_deep <- function(files,reference,bed,chunk = 1000000L) {
    stopifnot(length(files) == 2L,all(file.exists(files)),!any(grepl("_CA_",basename(files),fixed = TRUE)))
    index <- Rsamtools::scanFaIndex(reference)
    symbols <- as_bed_ranges(bed)
    totals <- list()
    for (file in files) {
        input <- gzfile(file,"rt")
        metrics <- list()
        readLines(input,n = 1L)
        repeat {
            lines <- readLines(input,n = chunk)
            if (!length(lines)) break
            d <- read_methylkit(lines)
            d[, `:=`(is_ca = FALSE,category = chromosome_group(chr))]
            for (ch in unique(d$chr)) {
                match_id <- which(as.character(GenomicRanges::seqnames(index)) == ch)
                if (!length(match_id)) next
                nt <- Rsamtools::scanFa(reference,index[match_id])[[1]]
                d[chr == ch,is_ca := is_CA(nt,base,strand)]
            }
            metrics[[length(metrics)+1L]] <- d[,.(total_sites = .N,ca_sites = sum(is_ca),
                total_cov = sum(as.numeric(coverage)),ca_cov = sum(as.numeric(coverage[is_ca])),
                total_meth_reads = sum(amount),ca_meth_reads = sum(amount[is_ca])),by = .(category,chr)]
            for (name in c("CH","CA")) {
                values <- gene_counts(d,symbols,name)
                totals[[name]] <- if (is.null(totals[[name]])) values else Map("+",totals[[name]],values)
            }
        }
        close(input)
        by_chr <- rbindlist(metrics)[,lapply(.SD,sum),by = .(category,chr)]
        totals[[basename(file)]] <- list(chromosomes = by_chr,
             categories = by_chr[,lapply(.SD,sum),by = category,.SDcols = setdiff(names(by_chr),c("category","chr"))])
    }
    for (name in c("CH","CA")) {
        control <- totals[[name]]$spike
        stopifnot(control[1] > 0L)
        totals[[name]]$lambda <- control[3] / control[2]
    }
    totals
}

# The pilot inputs use different counting units. EM records contain one
# position and a depth. A WGBS record reports one read, with uppercase
# X/H indicating a protected call in the corresponding sequence context.
pilot_rows <- function(lines,method) {
    if (method == "emseq") {
        x <- read_methylkit(lines)
        x <- x[coverage > 0,.(chr,base,total = coverage,protected = floor(amount+.5))]
    } else {
        stopifnot(method == "wgbs")
        x <- fread(text = paste0(paste(lines,collapse = "\n"),"\n"),sep = "\t",header = FALSE,
             select = 3:5,col.names = c("chr","base","call"))
        x[, `:=`(total = 1L,protected = as.integer(call %in% c("X","H")))]
    }
    x[grepl("^chr([0-9]+|[XYM])$",chr),.(chr,base,total,protected)]
}
# Stream one chromosome at a time. Merge all evidence at a position
# before dividing. The bedGraph used the default six significant digits
# printed by awk and the resulting BigWig stores single-precision values.
pilot_bedgraph <- function(files,method,ch,chunk = 1000000L) {
    stopifnot(length(files) == 2L,all(file.exists(files)))
    partial <- list()
    for (file in files) {
        input <- gzfile(file,"rt")
        repeat {
            lines <- readLines(input,n = chunk)
            if (!length(lines)) break
            lines <- lines[!grepl("^(Bismark|chrBase)",lines)]
            if (!length(lines)) next
            x <- pilot_rows(lines,method)
            partial[[length(partial)+1L]] <- x[chr == ch,.(m = sum(protected),n = sum(total)),by = base]
        }
        close(input)
    }
    x <- rbindlist(partial)[,.(m = sum(m),n = sum(n)),by = base][order(base)]
    stopifnot(all(x$m >= 0 & x$m <= x$n),all(x$n > 0))
    x[,.(chr = ch,start = base-1L,end = base,signal = as.numeric(sprintf("%.6g",m/n)))]
}
