# 66_noncg/section_66l1_combined_sites.R
# Which group-average EM measurements are observed at the same CH positions?
# Unit  one covered cytosine, then one full or matched interval by context
# Inputs  66e1 intervals, 66k5 matches, 66m1 selected ATAC elements,
#         mm10 and the two transferred nonCG group-average tracks
# Outputs  66_noncg/combined/{chr}.rds and {chr}_checks.tsv
# Working directory  research/R. Rscript 66_noncg/section_66l1_combined_sites.R

suppressPackageStartupMessages({ library(data.table); library(Rsamtools) })
source("66_noncg/shared_non_cg.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/combined"
dir.create(out,showWarnings = FALSE)
reference <- file.path(Sys.getenv("WORK","/data2/codex/work"),"reference_data/mm10.fa")
sizes <- fread(paste0(reference,".fai"),header = FALSE)
base <- file.path(Sys.getenv("REPOS","/data2/codex/repos"),"new/noncg-combined")
groups <- c("ctrl","mut")
paths <- setNames(file.path(base,paste0("nonCG_",groups,".bw")),groups)
all_chr <- paste0("chr",c(1:19,"X","Y","M"))
targets <- strsplit(Sys.getenv("NONCG_CHROMS",paste(all_chr,collapse = ",")),",",fixed = TRUE)[[1]]
stopifnot(all(targets %in% all_chr))
chunk <- 4000000L
np <- reticulate::import("numpy",convert = FALSE)
pybw <- reticulate::import("pyBigWig",convert = FALSE)
contexts <- c("CAC","CAother","CC","CTC","otherCT","invalid")
category <- c(1L,2L,2L,2L,3L,4L,5L,6L)
code_map <- category[ifelse(is.na(pair_code),8L,pair_code)]
stopifnot(identical(pair_contexts,c("CAC","CAA","CAG","CAT","CC","CTC","otherCT")))

# 66l1.1  A negative tile row is unique only within its chromosome
# The three ATAC zones carry 66m1's site ID in the row field. No
# DNA-sign filter enters the combined-track assignments.
regions <- readRDS("66_noncg/tables/pilot_regions.rds")
assayed <- regions[feature %in% c("gene","GST401","GSTbroad"),.(chr,start,end,row,feature)]
accessible <- readRDS("66_noncg/spatial/intervals.rds")[assay == "atac"]
pair <- readRDS("66_noncg/tables/motif_matched_pairs.rds")[subset == "main" & emseq_CAother != 0]
windows <- rbind(assayed,
   accessible[,.(chr = chrom,start = center-200L,end = center+201L,row = id,feature = "core")],
   accessible[,.(chr = chrom,start = center-2000L,end = center-500L,row = id,feature = "left")],
   accessible[,.(chr = chrom,start = center+501L,end = center+2001L,row = id,feature = "right")],
   pair[,.(chr,start = CAC_start,end = CAC_start+200L,row,feature = "pair_CAC")],
   pair[,.(chr,start = CTC_start,end = CTC_start+200L,row,feature = "pair_CTC")])
stopifnot(!anyDuplicated(windows,by = c("chr","feature","row")),all(windows$start < windows$end))
print(windows[, .N,by = feature])

# 66l1.2  Split only at requested interval endpoints
# Coordinates use the zero-based reference cytosine. For each shared
# site count once in each overlapping interval, with both fractions.
measure_chromosome <- function(ch) {
    length_bp <- sizes[V1 == ch,V2]
    sequence <- scanFa(reference,GRanges(ch,IRanges(1L,length_bp)))[[1]]
    ref <- padded_reference(sequence)
    position <- windows[chr == ch]
    cuts <- sort(unique(c(0L,position$start,position$end,length_bp)),method = "radix")
    stopifnot(cuts[1] == 0L,tail(cuts,1) == length_bp)
    tracks <- lapply(paths,pybw$open)
    on.exit(invisible(lapply(tracks,function(f) f$close())))
    stopifnot(all(vapply(tracks,function(f) reticulate::py_to_r(f$chroms(ch)),1L) == length_bp))
    fields <- c("n","ctrl","mut")
    bins <- array(0,c(length(cuts),length(contexts),3L),dimnames = list(NULL,contexts,fields))
    support <- c(ctrl = 0,mut = 0,common = 0,nonCH = 0)
    probes <- list()
    for (lo in seq.int(0L,length_bp-1L,by = chunk)) {
        hi <- min(lo+chunk,length_bp)
        values <- lapply(tracks,function(f) array_from_file(f$values(ch,as.integer(lo),as.integer(hi),numpy = TRUE)))
        observed <- lapply(values,is.finite)
        support[groups] <- support[groups] + vapply(observed,sum,0)
        index <- which(observed$ctrl & observed$mut)
        if (!length(index)) next
        p <- index + lo-1L
        code <- context_at(ref,p)
        support["common"] <- support["common"] + length(p)
        support["nonCH"] <- support["nonCH"] + sum(code == 16L)
        # Independent interval lookups at the first, middle and last
        # shared cytosines of this chunk, including the sequence context.
        for (id in c(1L,length(p)%/%2L+1L,length(p))) {
            coord <- as.integer(p[id])
            direct <- direct_context(sequence,coord)
            stopifnot(direct == code[id])
            for (group in groups) {
                run <- tracks[[group]]$intervals(ch,coord,coord+1L)
                interval <- array_from_file(np$asarray(run,dtype = "float64"))
                stopifnot(nrow(interval) == 1L,interval[1,1] <= coord,interval[1,2] > coord,
                          interval[1,3] == values[[group]][index[id]])
                probes[[length(probes)+1L]] <- data.table(chr = ch,position = coord,code = direct,
                                         group,value = interval[1,3])
            }
        }
        # First accumulate within chunk and then combine neighboring
        # chunk contributions in chromosomal order at double precision.
        first <- findInterval(lo,cuts)
        last <- findInterval(hi,cuts,left.open = TRUE)
        edges <- cuts[first:(last+1L)]
        bin <- findInterval(p,edges)
        n <- last-first+1L
        stopifnot(all(bin >= 1L & bin <= n))
        cell <- bin + (code_map[code+1L]-1L)*n
        dest <- (first+1L):(last+1L)
        bins[dest,,"n"] <- bins[dest,,"n"] + matrix(tabulate(cell,n*6L),nrow = n)
        for (group in groups) {
            rate <- values[[group]][index]
            stopifnot(all(rate >= 0 & rate <= 1))
            sums <- rowsum(rate,cell,reorder = FALSE)
            total <- numeric(n*6L)
            total[as.integer(rownames(sums))] <- sums[,1L]
            bins[dest,,group] <- bins[dest,,group] + matrix(total,nrow = n)
        }
    }
    if (ch %in% paste0("chr",1:19)) stopifnot(support["nonCH"] < support["common"] * .001)

    # 66l1.3  Subtract prefix sums to return to the requested geometry
    # Do this for the two condition sums and the shared-site denominator.
    left <- match(position$start,cuts)
    right <- match(position$end,cuts)
    prefix <- array_from_file(np$cumsum(np$array(bins),axis = 0L,dtype = "float64"))
    dimnames(prefix) <- dimnames(bins)
    for (name in contexts[1:5]) for (field in fields) {
        position[, (paste(name,field,sep = "_")) := prefix[right,name,field] - prefix[left,name,field]]
    }
    checks <- rbindlist(probes)
    qc <- data.table(chr = ch,n_ctrl = support["ctrl"],n_mut = support["mut"],n_common = support["common"],
              n_nonCH = support["nonCH"],n_checked = nrow(checks))
    print(qc)
    write_precise(checks,file.path(out,paste0(ch,"_checks.tsv")))
    saveRDS(list(windows = position,qc = qc),file.path(out,paste0(ch,".rds")))
}
for (ch in targets) {
    measure_chromosome(ch)
    cat("Saved",ch,"group-average EM measurements in",out,"\n")
    invisible(gc(FALSE))
}
