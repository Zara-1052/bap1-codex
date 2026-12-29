# 92_provenance/section_92e_compartment_counts.R
# How do omitted mates, unclean PC1 bins and transgene regions alter the counts?
# Unit  unique fragment midpoint, classified at 50 bp and matched at 25 kb
# Inputs  22a–d masks, distance strata and public midpoints, 91b mate tables
# Outputs  92_provenance/tables/compartment/ with counts by library and territory
# Working directory  research/R. Rscript 92_provenance/section_92e_compartment_counts.R

source("92_provenance/mask_counts.R")
root <- "22_ubiquitin/tables"
out <- "92_provenance/tables/compartment"
folder <- file.path(out,"per_library")
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
tads <- "/data2/codex/repos/mariner_hi-c/tads"
lab_mask <- "/data2/rs_256/workdir/Func_annotation_v2/250123blacklist.bed"
pc <- fread(file.path(root,"pc_quintiles.tsv.gz"))
registry <- fread(file.path(root,"library_key.tsv"),colClasses=list(character=c("unit","date")))
paths <- fread("91_alignment/tables/alignments.tsv")
focus <- Sys.getenv("AUDIT_COMPARTMENT_IDS","")

# 92e.1  Keep the original PC1 cut points fixed ----------------------------
# Missing and dirty PC1 bins are different. For the clean-only sensitivity
# move an unclean bin to quintile -1 without recalculating any boundary.
cre <- fread(file.path(tads,"cre_artifact_blacklist.bed"),header=FALSE,
             col.names=c("chrom","start","end","region"))
excluded <- rbind(read_bed(lab_mask),read_bed(file.path(tads,"mm10-blacklist.v2.bed")))
excluded[,region:=paste0(chrom,":",start,"-",end)]
cre[,ordinal:=.I]
excluded[,ordinal:=.I]
mask_list <- list(cre=cre,blacklist=excluded)
write_precise(rbindlist(mask_list,idcol="rule"),file.path(out,"mask_intervals.tsv"))
print(pc[,.(bins=.N,missing_adult=sum(is.na(adult_ctrl)),missing_P13=sum(is.na(P13_ctrl)),unclean=sum(!clean))])
annotations <- lapply(mouse_autosomes,function(chr) {
    chrom <- readRDS(file.path(root,"labels",paste0(chr,".rds")))
    bands <- readRDS(file.path(root,"labels",paste0(chr,"_pc.rds")))
    n <- length(chrom$lab)
    x <- pc[pc$chrom==chr][order(start)]
    position <- (seq_len(n)-1L)*50L
    j <- findInterval(position,x$start)
    covered <- j>0L & position<x$end[pmax(1L,j)]
    clean <- rep(FALSE,n)
    clean[covered] <- x$clean[j[covered]]
    stopifnot(identical(bands$adult>=0L,covered),identical(bands$P13>=0L,covered))
    list(cls=as.integer(chrom$lab),overlay=as.integer(chrom$ovl),
         adult=bands$adult,P13=bands$P13,dist=bands$dist,clean=clean,
         cre=mask_owner(n,cre[cre$chrom==chr]),blacklist=mask_owner(n,excluded[excluded$chrom==chr]))
})
names(annotations) <- mouse_autosomes
# Calculate territory independently of every observed library.
territory <- lapply(annotations,function(ann) {
    b <- seq_along(ann$cls)
    list(all=cell_count(ann,b),clean=cell_count(ann,b,TRUE),cre=cre_count(ann,b),
         removal=footprint(ann,b,ann$cre,nrow(cre)),blacklist=footprint(ann,b,ann$blacklist,nrow(excluded)))
})
sum_territory <- function(key) Reduce("+",lapply(territory,"[[",key))
territories <- rbindlist(list(all=cell_table(sum_territory("all")),clean=cell_table(sum_territory("clean"))),
                       idcol="territory")
setnames(territories,"n","bins")
write_precise(territories,file.path(out,"territory.tsv"))
cre_area <- cre_table(sum_territory("cre"))
setnames(cre_area,"n","bins")
write_precise(cre_area,file.path(out,"cre_territory.tsv"))
area <- list(cre=combine_footprints(lapply(territory,"[[","removal")),
             blacklist=combine_footprints(lapply(territory,"[[","blacklist")))
saveRDS(area,file.path(out,"class_territory.rds"))

# 92e.2  Trace the same assigned bins through both masks -------------------
# The 22d public histone profiles are already unique MAPQ >=30 midpoints.
# Keep their multiplicity when several coordinates land in the same bin.
public_counts <- function(info) {
    region <- both <- list()
    cells <- protected <- integer(288L)
    cre_cells <- integer(576L)
    for (chr in mouse_autosomes) {
        ann <- annotations[[chr]]
        x <- readRDS(file.path(root,"midpoints",paste0(info$srr,"_",chr,".rds")))
        active <- which(x>0L)
        b <- rep.int(active,x[active])
        region[[chr]] <- footprint(ann,b,ann$cre,nrow(cre))
        both[[chr]] <- footprint(ann,b,ann$blacklist,nrow(excluded))
        cre_cells <- cre_cells+cre_count(ann,b)
        cells <- cells+cell_count(ann,b,TRUE,"adult")
        protected <- protected+cell_count(ann,b,TRUE,"P13")
    }
    list(cre=combine_footprints(region),blacklist=combine_footprints(both),
         cre_cells=cre_table(cre_cells),clean=rbind(cell_table(cells)[,pc_ref:="adultPC1"],
                       cell_table(protected)[,pc_ref:="P13PC1"]))
}

# 92e.3  The 91b BAMs allow several choices of mapping quality ---------------
# The earlier RING1B Cre test used the half-pair set. The validator's
# independent reconstruction used positive TLEN on either mate. Preserve
# maps with read-1 MAPQ, pair minimum and leftmost-mate MAPQ separately.
lab_counts <- function(info) {
    x <- as.data.table(read_parquet(paired_path(info$id),c("ch","left","span","mq1","mq2","tlen_pos")))
    x <- x[ch<=19 & span>0]
    setorder(x,ch,left,span)
    edge <- findInterval(0:19,x$ch)
    versions <- c("half","fixed","both","left","all_copies")
    totals <- matrix(0,nrow=length(versions),ncol=288L,dimnames=list(versions,NULL))
    clean <- array(0L,c(288,2))
    cre_cells <- integer(576L)
    before <- setNames(numeric(length(versions)),versions)
    for (j in 1:19) {
        ann <- annotations[[j]]
        a <- x[seq.int(edge[j]+1L,edge[j+1L])]
        k <- as.numeric(a$left)*65536+a$span
        bins <- pmin((a$left+a$span%/%2L)%/%50L+1L,length(ann$cls))
        pass <- list(half=a$mq1>=30 & a$tlen_pos==1L,fixed=a$mq1>=30,
                     both=pmin(a$mq1,a$mq2)>=30,left=ifelse(a$tlen_pos==1,a$mq1,a$mq2)>=30,
                     all_copies=pmin(a$mq1,a$mq2)>=30)
        for (v in versions) {
            i <- which(pass[[v]])
            before[v] <- before[v]+length(i)
            if (v!="all_copies") i <- i[!duplicated(k[i])]
            b <- bins[i]
            totals[v,] <- totals[v,]+cell_count(ann,b)
            if (v=="fixed") {
                clean[,1] <- clean[,1]+cell_count(ann,b,TRUE)
                clean[,2] <- clean[,2]+cell_count(ann,b,TRUE,"P13")
            }
            if (v=="half" && info$mark=="ring1b") cre_cells <- cre_cells+cre_count(ann,b)
        }
    }
    list(quality=before,cells=rbindlist(lapply(versions,function(v) cell_table(totals[v,])[,version:=v])),
         clean=rbind(cell_table(clean[,1])[,pc_ref:="adultPC1"],cell_table(clean[,2])[,pc_ref:="P13PC1"]),
         cre_cells=if (info$mark=="ring1b") cre_table(cre_cells) else NULL)
}

# 92e.4  Which libraries entered the additional audit? ---------------------
# The audit's fixed and clean runs omitted adult K4, K27me1 and K27me3.
# Clean-only also omits K27ac. Preserve the larger 22d chronology separately.
jobs <- registry[input=="lab_bam" | (stage=="adult" & mark=="ub")]
jobs[paths,on=.(library=sample),id:=i.lib]
stopifnot(nrow(jobs)==44L,!anyDuplicated(jobs$name),!anyNA(jobs[input=="lab_bam",id]))
write_precise(jobs,file.path(out,"registry.tsv"))
if (nzchar(focus)) {
    desired <- strsplit(focus,",",fixed=TRUE)[[1]]
    stopifnot(all(desired %in% jobs$name))
    jobs <- jobs[match(desired,name)]
}
for (i in seq_len(nrow(jobs))) {
    info <- jobs[i]
    result <- if (info$input=="lab_bam") lab_counts(info) else public_counts(info)
    saveRDS(result,file.path(folder,paste0(info$name,".rds")))
    cat(format(Sys.time()),info$name,"assigned",sum(result$clean$n)/2,"templates\n")
    invisible(gc(FALSE))
}
cat("Saved mask and compartment counts in",out,"\n")
