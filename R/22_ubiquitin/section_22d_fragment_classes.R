# 22_ubiquitin/section_22d_fragment_classes.R
# How much of each library falls in each control class or H2AK119ub overlay?
# Unit: a unique midpoint on one autosome. Keep counts by library.
# Inputs: labels from 22a–c, 20a–c fragments, alternate remappings and
# retained adult H3K27me3 fragments. The controls and mutants are distinct.
# Outputs: tables/library_key.tsv and tables/counts/*.rds with the exact
# pre-filter, quality, collapsed, class, overlay, segment and peak counts.
# Working directory: research/R
# Rscript 22_ubiquitin/section_22d_fragment_classes.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("22_ubiquitin/bin_annotations.R")
source("22_ubiquitin/library_counts.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
pair_dir <- Sys.getenv("BAP1_PAIR_DIR")
epi <- "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi"
out <- "22_ubiquitin/tables"
bin_dir <- file.path(out,"midpoints")
count_dir <- file.path(out,"counts")
for (path in c(bin_dir,count_dir,file.path(count_dir,"historical"),file.path(count_dir,"full_reference")))
  dir.create(path,recursive=TRUE,showWarnings=FALSE)
index <- fread("/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa.fai",header=FALSE)
genome_size <- index$V2[match(mouse_autosomes,index$V1)]

# 22d.1  Register the assay and collection before opening fragments ----
# The early histone libraries and RING1B use a distinct read-1 counting
# route. The release contains a separate adult H3K27me3 alignment set.
public <- fread("20_fragments/tables/public_metadata.tsv")
marks <- c(H2AK119ub="ub", H3K27ac="ac", H3K27me3="me3", H3K4me3="k4", H3K27me1="me1")
public[, assay:=sub("_.*","",xml_title)]
libraries <- public[assay %in% names(marks),
   .(library=public_name,name=public_name,assay,stage=ifelse(grepl("_early_",xml_title),"P12","adult"),
     mark=unname(marks[assay]),genotype=ifelse(endsWith(xml_title,"control"),"ctrl","mut"),
     date=as.character(collection_date),sex,age,srr=run_accession)]
libraries[, unit:=date]
libraries[, input:=fcase(stage=="P12","lab_bam",mark=="me3","public_me3",default="public")]
stopifnot(all(grepl("Mut",libraries$library)==(libraries$genotype=="mut")))
local <- fread("20_fragments/tables/local_bams.tsv")
ring <- local[assay=="Ring1B",.(library=sample,assay="RING1B",stage="adult",mark="ring1b",
                                 genotype=gt,bam,role)]
ring[, date:=sub("^sorted_([0-9]+)_.*","\\1",basename(bam))]
ring[, index:=as.integer(sub(".*_index_([0-9]+)_.*","\\1",basename(bam)))]
ring[, name:=paste("RING1B",date,index,genotype,sep="_")]
ring[, unit:=paste0(date,"_pair",(index+1L)%/%2L)]
ring[, input:="lab_bam"]
stopifnot(all((ring$date=="260810") == (ring$role=="primary")))
libraries <- rbindlist(list(libraries,ring[, !c("bam","index")]),fill=TRUE)
libraries[is.na(role),role:="primary"]
stopifnot(!anyDuplicated(libraries$library), !anyDuplicated(libraries$name),
          sum(libraries$input=="lab_bam")==32L)
print(libraries[,.N,by=.(assay,stage,input,role)])
fwrite(libraries,file.path(out,"library_key.tsv"),sep="\t",na="NA")

# 22d.2  Keep the six adult ub remappings as a separate experiment ----
alternate <- libraries[stage=="adult" & mark=="ub"]
alternate[, available:=file.exists(file.path(work,"retained/masking/fragments",paste0(srr,".parquet")))]
print(alternate[,.(library,srr,available)])
alternate <- alternate[available==TRUE]
alternate[, c("input","available"):=list("remapped",NULL)]
jobs <- rbind(libraries,alternate,use.names=TRUE)
jobs[, id:=paste0(ifelse(input=="remapped","full_",""),library)]
stopifnot(!anyDuplicated(jobs$id))

# 22d.3  Keep every bin's class and overlay in a separate code ----
# One chromosome at a time, line up the control-domain masks, locus type,
# expression tiers, distances and age-specific compartment labels. The
# class and DiffBind code jointly give 8 × 4 possible cells.
codes <- lapply(mouse_autosomes,bin_codes,path=file.path(out,"labels"))
names(codes) <- mouse_autosomes
print(data.table(bin=0:5,class=class_names[codes$chr1$cell[1:6]%/%4L+1L],
                 overlay=overlay_names[codes$chr1$cell[1:6]%%4L+1L]))
territory <- rbindlist(lapply(names(scheme_sizes),function(k) {
  counts <- Reduce("+",lapply(codes,function(x)tabulate(x[[k]]+1L,nbins=scheme_sizes[k])))
  keep <- which(counts>0L)
  data.table(scheme=k,code=keep-1L,bins=counts[keep])
}))
fwrite(territory,file.path(out,"variant_territory.tsv"),sep="\t")
ac <- read_bed(file.path(epi,"K27ac_ctrl.bed"))
ac[, id:=paste0(chrom,":",start,"-",end)]
stopifnot(!anyDuplicated(ac$id))
fwrite(ac,file.path(out,"ac_elements.tsv"),sep="\t")
atac <- read_bed(file.path(epi,"ATAC_ctrl.bed"))
atac[, center:=(start+end)%/%2L]
centers <- split(atac$center,atac$chrom)
centers <- lapply(centers,sort)
atac[, class:=codes[[chrom[1L]]]$cell[center%/%50L+1L]%/%4L,by=chrom]
print(atac[,.N,by=class])
fwrite(atac,file.path(out,"atac_centers.tsv"),sep="\t")

# 22d.4  Make the midpoint and denominator explicit ----
# Choose unique endpoints after MAPQ ≥30. Unlike section 20d, the right
# middle base of an even-length fragment is used. Store how many counts
# would move to a different bin and how many would change class or overlay.
# A label of 7 means unreadable. Keep these rows until denominators are set.
focus <- Sys.getenv("BAP1_CHROMATIN_SAMPLES")
if (nzchar(focus)) jobs <- jobs[id %in% strsplit(focus,",",fixed=TRUE)[[1L]]]
stopifnot(nrow(jobs)>0L)
for (i in seq_len(nrow(jobs))) {
  sample <- jobs[i]
  cat(format(Sys.time()),sample$id,"reading",sample$input,"\n")
  fragments <- library_fragments(sample,work,pair_dir)
  if (i==1L) {
    exam <- head(fragments[ch==1L & mapq>=30L])
    exam[, midpoint:=left+span%/%2L]
    exam[, cell:=codes$chr1$cell[midpoint%/%50L+1L]]
    exam[, c("class","overlay"):=list(class_names[cell%/%4L+1L],overlay_names[cell%%4L+1L])]
    print(exam)
  }
  # Carry both TLEN directions through the primary analysis. Recreate the
  # additional selection on positive TLEN only for the 32 affected libraries.
  versions <- if (sample$input=="lab_bam") c("all","historical") else "all"
  for (version in versions) {
    destination <- if (version=="historical") file.path(count_dir,"historical") else
      if (sample$input=="remapped") file.path(count_dir,"full_reference") else count_dir
    result <- measure_library(fragments,sample,codes,ac,centers,genome_size,version,bin_dir)
    print(result$counts[,.(n_all,n_q30,n_unique,readable_total,midpoint_cell_changes)])
    saveRDS(result,file.path(destination,paste0(sample$library,".rds")))
    rm(result)
  }
  cat(format(Sys.time()),sample$id,"saved",paste(versions,collapse=" and "),"\n")
  rm(fragments)
  gc(verbose=FALSE)
}
cat("Saved class counts and measurement tables in",count_dir,"\n")
