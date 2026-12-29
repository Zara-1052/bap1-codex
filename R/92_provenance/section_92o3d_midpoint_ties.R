# 92_provenance/section_92o3d_midpoint_ties.R
# Does changing the peak start alter the effect of a fragment midpoint tie?
# Unit  unique even-length fragment straddling a 50 bp bin boundary
# Inputs  92o3 labels, 22d library key, 91b primary mates and public fragments
# Outputs  92_provenance/tables/overlay/midpoint_ties.tsv and midpoint_examples.tsv.gz
# Working directory  research/R. Rscript 92_provenance/section_92o3d_midpoint_ties.R

source("91_alignment/paired_reads.R")
source("22_ubiquitin/bin_annotations.R")
out <- "92_provenance/tables/overlay"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
libraries <- fread("22_ubiquitin/tables/library_key.tsv")
local <- fread("91_alignment/tables/alignments.tsv")
libraries[local,on=.(library=sample),id:=i.lib]
masks <- lapply(mouse_autosomes,function(chr) {
    z <- readRDS(file.path(out,"labels",paste0(chr,".rds")))
    list(original=as.raw(z$lab*4L+z$historical),corrected=as.raw(z$lab*4L+z$ovl))
})

# 92o3d.1  Consider only central-base choices that can change the bin ----
# There is a tie only for an even span. The two central bases cross a bin
# boundary only if the right central base is a multiple of 50. Both tests
# are functions of the endpoints, so they commute with duplicate collapse.
boundary_centers <- function(record) {
    if (record$input=="lab_bam") {
        x <- as.data.table(read_parquet(paired_path(record$id),c("ch","left","span","mq1")))
        setnames(x,"mq1","mapq")
    } else {
        folder <- if (record$input=="public") "fragments" else "opus/fragments_me3_adult"
        file <- file.path(work,"retained",folder,paste0(record$srr,".parquet"))
        x <- as.data.table(read_parquet(file,c("ch","left","span","mapq")))
    }
    y <- x[ch<=19L & span>0L & mapq>=30L & span%%2L==0L &
           (left+span%/%2L)%%50L==0L,.(ch,left,span)]
    y <- unique(y,by=c("ch","left","span"))
    y[,right_bin:=(left+span%/%2L)%/%50L+1L]
    stopifnot(min(y$right_bin)>1L)
    y
}

# 92o3d.2  Check both neighboring assignments under each origin -----------
# A change in grid position can leave both class and overlay unchanged.
# Keep only examples where the origin affects this binary decision.
summaries <- examples <- list()
for (i in seq_len(nrow(libraries))) {
    info <- libraries[i]
    y <- boundary_centers(info)
    decisions <- y[,{
        mask <- masks[[.BY$ch]]
        idx <- right_bin
        list(left=left,span=span,midpoint=left+span%/%2L,
             as_read=mask$original[idx]!=mask$original[idx-1L],
             workbook=mask$corrected[idx]!=mask$corrected[idx-1L])
    },by=ch]
    summaries[[i]] <- decisions[,.(library=info$library,midpoint_bin_changes=.N,
            earlier_cell_changes=sum(as_read),midpoint_cell_changes=sum(workbook),
            became_different=sum(!as_read & workbook),became_same=sum(as_read & !workbook))]
    examples[[i]] <- decisions[as_read!=workbook][,library:=info$library]
    cat(format(Sys.time()),info$library,nrow(y),"boundary ties,",nrow(examples[[i]]),"changed\n")
    invisible(gc(FALSE))
}
write_precise(rbindlist(summaries),file.path(out,"midpoint_ties.tsv"))
write_precise(rbindlist(examples),file.path(out,"midpoint_examples.tsv.gz"))
cat("Saved midpoint tie diagnostics in",out,"\n")
