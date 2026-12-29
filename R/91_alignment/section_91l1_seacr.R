# 91_alignment/section_91l1_seacr.R
# Do the same RING1B and P12 H2AK119ub regions survive a read-filter change?
# Unit  contiguous positive coverage block and merged SEACR interval
# Inputs  four 91b laboratory fragment tables and mm10 reference lengths
# Outputs  91_alignment/tables/recall/ with cutoffs, calls and edge effects
# Working directory  research/R. Rscript 91_alignment/section_91l1_seacr.R

suppressPackageStartupMessages(library(IRanges))
source("91_alignment/peak_calling.R")
source("91_alignment/seacr.R")
index <- "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa.fai"
lengths <- fread(index,header=FALSE)[,.(chrom=V1,bases=V2)]
libraries <- c("RING1B_260810_5_ctrl","RING1B_260810_6_mut","P12ub_ctrl1","P12ub_mut1")
settings <- c("F0","Q10","D")
fraction <- .01
focus <- Sys.getenv("AUDIT_SEACR_IDS","")
if (nzchar(focus)) {
    choose <- strsplit(focus,",",fixed=TRUE)[[1]]
    stopifnot(all(choose %in% libraries))
    libraries <- choose
}

# 91l1.1  Build integer coverage in the historical lexical chromosome order
# The original command emitted nonzero bedGraph rows only. SEACR dropped
# the first row as though it were a header and failed to flush the final
# block and final merged output. Both calculations use the same fragments.
coverage_blocks <- function(selected) {
    chromosomes <- sort(primary[unique(selected$ch)],method="radix")
    ends <- findInterval(0:21,selected$ch)
    rows <- vector("list",length(chromosomes))
    for (i in seq_along(chromosomes)) {
        chr <- chromosomes[i]
        j <- match(chr,primary)
        records <- selected[seq.int(ends[j]+1L,ends[j+1L])]
        rows[[i]] <- positive_blocks(records,chr,lengths[chrom==chr,bases],first_row=i==1L)
    }
    rows
}

# 91l1.2  Compare the original and fully emitted thresholds ----------------
# The output for downstream comparison consists of BED intervals. Store
# lost or gained coordinates separately even if the count is unchanged.
recount <- function(id,x,option) {
    selected <- choose_templates(x,option)
    cat(format(Sys.time()),id,option,nrow(selected),"fragments\n")
    pieces <- coverage_blocks(selected)
    initial <- rbindlist(lapply(pieces,"[[","initial"))
    complete <- rbindlist(lapply(pieces,"[[","complete"))
    original <- call_blocks(initial,fraction,initial=TRUE)
    corrected <- call_blocks(complete,fraction)
    old <- original$regions
    new <- corrected$regions
    key <- c("chrom","start","end")
    lost <- old[!new,on=key]
    gained <- new[!old,on=key]
    summary <- rbind(original$summary,corrected$summary)
    summary[,`:=`(lib=id,setting=option,fragments=nrow(selected),
                  positive_runs=sum(vapply(pieces,"[[",1L,"rows")),lost=nrow(lost),gained=nrow(gained))]
    print(summary)
    prefix <- file.path(peak_dir,paste0(id,"_",option))
    saveRDS(list(peaks=old,corrected=new,summary=summary),paste0(prefix,"_SEACR.rds"))
    write_precise(rbindlist(list(removed=lost,added=gained),idcol="change"),
           paste0(prefix,"_edges.tsv.gz"))
}
for (id in libraries) {
    x <- read_templates(id)
    for (option in settings) {
        recount(id,x,option)
        invisible(gc(FALSE))
    }
}
cat("Saved both SEACR versions under",peak_dir,"\n")
