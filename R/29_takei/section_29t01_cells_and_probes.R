# 29_takei/section_29t01_cells_and_probes.R
# Which nuclei and which mm10 probe positions enter a cerebellar image profile?
# Unit of observation is one cell or one nominal 25 kb DNA probe locus.
# Inputs are the Takei mRNA clustering CSV, notebook, imaging sheet, probe
# annotations, 200 kb ensemble labels and the mm10 reference index.
# Outputs in tables include singlets, cells.tsv, markers.tsv, loci.rds and bins.rds.
# Working directory is research/R
# Rscript 29_takei/section_29t01_cells_and_probes.R

library(data.table)
setDTthreads(2L)
source("29_takei/spatial_inputs.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
study <- file.path(work,"retained/polycomb/takei")
index <- file.path(work,"reference_data/mm10.fa.fai")
out <- "29_takei/tables"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
autosomes <- paste0("chr",1:19)

# 29t01.1  Locate the published cell and marker assignments ----
# Extract the literal label lists as text without executing notebook cells.
# The image channels listed in the spreadsheet include several that the
# authors did not use for their selected marker comparison.
notebook <- jsonlite::read_json(file.path(study,"peaks.ipynb"))
label_list <- function(cell,variable) {
  code <- paste0(unlist(notebook$cells[[cell+1L]]$source),collapse="")
  expression <- paste0(variable," *= *\\[[^]]+\\]")
  value <- regmatches(code,regexpr(expression,code))
  stopifnot(length(value)==1L)
  quoted <- gsub("'",'"',sub("^[^=]*= *","",value),fixed=TRUE)
  jsonlite::fromJSON(quoted)
}
clusters_from_source <- label_list(5L,"leidens1")
types_from_source <- label_list(5L,"cell_types1")
selected <- label_list(8L,"select_markers")
stopifnot(identical(setNames(types_from_source,clusters_from_source),ensemble),
          all(c("H3K27me2","H3K27me3") %in% selected),!("H3K36me2" %in% selected))
antibodies <- as.data.table(readxl::read_excel(file.path(study,"imaging.xlsx")))
stopifnot(!anyDuplicated(antibodies$Target),nrow(antibodies)==54L,
          setequal(antibodies$Channel,1:2),uniqueN(antibodies$HybCycle)==27L)
antibodies[,selected_notebook := Target %in% selected]
print(antibodies[Target %in% c("H3K27me2","H3K27me3","H3K36me2")])
write_precise(antibodies,file.path(out,"markers.tsv"))
saveRDS(selected,file.path(out,"selected_markers.rds"))

# 29t01.2  Keep doublets and cells outside the five profiles visible ----
# The same cell number can occur in different fields. A doublet flag excludes
# a cell before any probe or antibody is considered.
roster <- takei_csv(file.path(study,"clustering.csv"))
stopifnot(!anyDuplicated(roster,by=identity_fields))
roster[,cell_type := unname(cell_types[as.character(leiden)])]
roster[is.na(cell_type),cell_type := "outside_ensemble"]
doublets <- roster[doublet==1L]
singlets <- roster[doublet==0L]
cells <- singlets[,.(n=.N),by=.(cell_type,leiden,rep,fov)][order(cell_type,leiden,rep,fov)]
cat(nrow(doublets),"doublets and",nrow(singlets),"singlets\n")
print(dcast(cells,cell_type~rep,value.var="n",fun.aggregate=sum))
write_precise(cells,file.path(out,"cells.tsv"))
write_precise(doublets,file.path(out,"doublets.tsv.gz"))
saveRDS(singlets,file.path(out,"singlets.rds"))

# 29t01.3  Place the probes on a regular grid ----
# Infer nominal starts from the bin label. The first observed 25 kb probe
# can lie inside the 200 kb interval. Keep both boundaries for inspection.
loci <- takei_csv(file.path(study,"annotation.csv"))
setnames(loci,c("name","200kb name","100kb name"),c("locus","bin_id","bin100"))
stopifnot(!anyDuplicated(loci$locus),!anyDuplicated(loci,by=c("chrom","start")),
          setequal(loci$chrom,c(autosomes,"chrX")),all(loci$end-loci$start==25000L),
          all(loci$start%%25000L==0L),all(loci$start%/%200000L==loci[["200kb bin"]]),
          all(loci$bin_id==paste0(loci$chrom,"-g",loci[["200kb bin"]])))
observed <- loci[,.(observed_start=min(start),observed_end=max(end),n_loci=.N),by=bin_id]
metadata <- takei_csv(file.path(study,"bin_metadata.csv"))
setnames(metadata,c("200kb name","start","end"),c("bin_id","source_start","source_end"))
first <- takei_csv(file.path(study,"leiden_0+1.csv"))
stopifnot(!anyDuplicated(first[["200kb name"]]),!anyDuplicated(metadata$bin_id),
          all(observed$bin_id %in% metadata$bin_id))
bins <- metadata[match(first[["200kb name"]],bin_id),.(bin_id,chrom,source_start,source_end,pct_gc)]
bins <- observed[bins,on="bin_id"]
stopifnot(all(bins$source_start==first$start),all(bins$n_loci %in% 1:8))
chromosomes <- fread(index,header=FALSE,select=1:2)
bins[,start := as.integer(sub(".*-g","",bin_id))*200000L]
bins[,end := pmin(start+200000L,chromosomes$V2[match(chrom,chromosomes$V1)])]
bins[,`:=`(complete=n_loci==8L,autosome=chrom %in% autosomes,probe_bp=n_loci*25000L)]
bins[,probe_fraction := probe_bp/(end-start)]
setcolorder(bins,c("bin_id","chrom","start","end","n_loci","probe_bp","probe_fraction",
                   "autosome","complete","observed_start","observed_end","source_start","source_end","pct_gc"))
stopifnot(!anyDuplicated(bins,by=c("chrom","start")),all(bins$probe_fraction<=1),
          all(bins$start>=0 & bins$observed_start>=bins$start & bins$observed_end<=bins$end),
          all(bins$source_start>=bins$start & bins$source_start<bins$end),
          bins[complete==TRUE,all(start==observed_start & end==observed_end)])
loci <- loci[,.(locus,chrom,start,end,bin_id,bin100,paint,in_medians=bin_id %in% bins$bin_id)]
cat(nrow(loci),"probe slots,",nrow(observed),"nominal regions,",nrow(bins),"profiled,",
    sum(bins$autosome & bins$complete),"complete autosomal regions\n")
print(head(bins[start!=source_start | end!=source_end]))
write_precise(observed[!bins,on="bin_id"],file.path(out,"excluded_regions.tsv"))
write_precise(bins,file.path(out,"bins.tsv.gz"))
saveRDS(loci,file.path(out,"loci.rds"))
saveRDS(bins,file.path(out,"bins.rds"))
cat("Saved tissue and genomic keys in",out,"\n")

