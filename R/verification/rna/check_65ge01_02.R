# Rscript verification/rna/check_65ge01_02.R in mariner_env from research/R.
source("verification/rna/exposure_checks.R")
checks <- list()
for (file in c("overlap_inputs.tsv","gst_backgrounds.tsv"))
  checks[[file]] <- compare_local(file)
checks$joint <- compare_local("old_fisher.tsv",y=read_lab("74_pairwise_fisher.tsv"))
current <- read_local("old_genes.tsv.gz")
master <- read_lab("59_quadrant_master.tsv")
cache <- read_lab("mecp2_gene_level_correlation.tsv")
coord <- read_lab("mecp2_coordinated_genes.tsv")
all <- read_lab("coordinated_changes.tsv")
go <- read_lab("72_neuronal_gene_set_go_derived.tsv")
old <- data.frame(gene=master$gene,selected=master$gene %in% cache$gene,
     available=is.finite(master$mecp2_nearest_fdr),
     up=with(master,is.finite(mecp2_nearest_fdr) & mecp2_nearest_fdr<.05 &
              is.finite(mecp2_mean_fold) & mecp2_mean_fold>0),
     neuronal=master$gene %in% go$gene,coordinated=master$gene %in% coord$gene)
checks$groups <- compare_local("all 59 assignments",current,old,keys="gene")
dna <- query_genes("coord_definition_membership.tsv.gz")
selected <- subset(dna,dmr_qvalue_mc<.05 & dmr_qvalue_hmc<.05)
checks$genes <- compare_sheet(data.frame(gene=selected$gene,coordinated_pattern=selected$coordinated),
                     all[c("gene","coordinated_pattern")],"co-significant symbols",key="gene")
# Invoke exactly the original bedtools version in a private temporary
# directory. Add a record number so identically positioned rows remain
# distinguishable after each independent exclusion.
bedtools <- "/usr/bin/bedtools"
cat(system2(bedtools,"--version",stdout=TRUE),"\n")
folder <- file.path(tempdir(),"backgrounds")
dir.create(folder,recursive=TRUE)
archive <- readLines("../logs/review_background_names.log")
source <- read_local("background_sources.tsv")
stopifnot(all(paste(source$sha256,source$path,sep="  ") %in% archive))
rows <- read_local("background_rows.rds")
mask <- source$path[1]
for (name in names(rows)) {
  d <- rows[[name]]
  path <- source$path[endsWith(source$path,paste0(gsub(" ","_",name,fixed=TRUE),".bed"))]
  stopifnot(length(path)==1L)
  original <- data.table::fread(path,header=FALSE,select=1:3,data.table=FALSE,
             col.names=c("chrom","start","end"))
  original$index <- seq_len(nrow(original))
  standard <- subset(original,grepl("^chr([1-9]|1[0-9])$",chrom))
  prefix <- file.path(folder,gsub(" ","_",name,fixed=TRUE))
  bed <- paste0(prefix,".bed")
  output <- paste0(prefix,"_kept.bed")
  data.table::fwrite(standard,bed,sep="\t",col.names=FALSE,quote=FALSE)
  code <- system2(bedtools,c("intersect","-v","-a",bed,"-b",mask),stdout=output)
  stopifnot(code==0L)
  retained <- read.delim(output,header=FALSE)
  checks[[name]] <- compare_sheet(data.frame(index=d$source_row[d$use]),data.frame(index=retained$V4),name)
}
for (name in names(rows)[!grepl("consensus",names(rows))]) {
  x <- rows[[name]]
  label <- strsplit(name," ",fixed=TRUE)[[1]][1]
  a <- file.path(folder,paste0(gsub(" ","_",name,fixed=TRUE),"_kept.bed"))
  b <- file.path(folder,paste0(label,"_consensus_kept.bed"))
  info <- system2(bedtools,c("intersect","-c","-a",a,"-b",b),stdout=TRUE)
  counts <- data.table::fread(text=paste(info,collapse="\n"),header=FALSE)
  checks[[paste(name,"links")]] <- compare_sheet(data.frame(index=x$source_row[x$use],n=x$overlap_n[x$use]),
                data.frame(index=counts$V4,n=counts$V5),paste(name,"every multiplicity"))
}
finish_gst(checks,"e01_02")
