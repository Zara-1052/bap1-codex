# 70_purkinje/section_70a_reference_files.R
# Which published Purkinje files, gene data and controls define the comparison?
# Unit: a versioned source file or a methylation track in the deposited series.
# Inputs: the local study archives, 41a file register and prior lab calculation.
# Outputs: 70_purkinje/tables/{public_sources,input_hashes,track_groups}.tsv
# Working directory: research/R
# Rscript 70_purkinje/section_70a_reference_files.R

source("shared/geo_records.R")
source("shared/precision.R")
tables <- "70_purkinje/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
folder <- file.path(work,"downloads/tet_reference")
purkinje <- file.path(work,"retained/development/purkinje")
lab <- file.path(repos,"mariner_hi-c/biomodal/downstream")
reference <- normalizePath("..")
tracks <- read.delim("41_development/tables/purkinje_files.tsv")
data.table::setDTthreads(1L)

# 1. Distinguish adult WT, adult triple knockout and two earlier
# stages. The knockout filenames and sample labels are preserved.
ages <- c("p0","p7","adult","tko")
select_track <- function(age) {
  file <- if (age=="tko") {
    sapply(c("methyl","hydroxymethyl"),function(k) {
      hit <- tracks$file[startsWith(tracks$file,"3228") & endsWith(tracks$file,paste0(".",k,"CpG.bw"))]
      stopifnot(length(hit)==1L)
      hit
    })
  } else paste0("purkinje_",age,"_",c("methyl","hydroxy"),"_CpG_merged.bw")
  data.frame(age,mark=c("m","h"),file=unname(file),sha256=tracks$sha256[match(file,tracks$file)])
}
groups <- do.call(rbind,lapply(ages,select_track))
stopifnot(!anyNA(groups),all(vapply(file.path(purkinje,tracks$file),file_sha,"")==tracks$sha256))
print(groups[c("age","mark","file")])
write_precise(groups,file.path(tables,"track_groups.tsv"))

# 2. Identify exact source versions. This is a reading list of
# local downloads, including the separate array study and controls.
github <- "https://raw.githubusercontent.com/"
meth <- paste0(github,"smithlabcode/methpipe/35bd2dfb8e0fabf4c373cc7fd09aa92532c7c66a/src/")
elife <- "https://cdn.elifesciences.org/articles/66973/elife-66973-"
geo <- "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc="
ena <- "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA700864&result=read_run&fields="
array <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE271nnn/GSE271375/suppl/"
urls <- c("methcounts.cpp"=paste0(meth,"analysis/methcounts.cpp"),
   "merge-methcounts.cpp"=paste0(meth,"utils/merge-methcounts.cpp"),
   "idat.tar"=paste0(array,"GSE271375_RAW.tar"),
   "accession.tsv"=paste0(ena,"run_accession,sample_alias,read_count,base_count,fastq_bytes,sra_bytes,experiment_title"),
   "fastq.tsv"=paste0(ena,"run_accession,sample_alias,fastq_ftp,fastq_md5"),
   "paper.xml"=paste0(github,"elifesciences/elife-article-xml/master/articles/elife-66973-v1.xml"),
   "tet1.csv.gz"=paste0(array,"GSE271375_Tet1_array_betas.csv.gz"),
   "manifest.tsv.gz"=paste0(github,"zhou-lab/InfiniumAnnotationData/main/Anno/MM285/MM285.mm10.manifest.tsv.gz"),
   "mlml.cpp"=paste0(meth,"mlml/mlml.cpp"),"qu.pdf"="https://smithlabresearch.org/papers/Qu_Bioinformatics_2013.pdf",
   "GSE271375_samples.soft"=paste0(geo,"GSE271375&targ=gsm&view=full&form=text"))
for (name in c("fig1-figsupp1","fig4-figsupp1","fig4-figsupp2","fig2","fig4"))
  urls[paste0(name,".jpg")] <- paste0(elife,name,"-v1.jpg")
for (n in 1:3) urls[paste0("supp",n,".xlsx")] <- paste0(elife,"supp",n,"-v1.xlsx")
for (name in c("oxBS_controls-v1.0.fa","oxBS_controls-v1.0.txt"))
  urls[name] <- paste0(github,"cegx-ds/cegx_bsExpress/df3ab7977775243ae227cfe7714fdce9469f1f4c/control_reference/",name)
urls["assay_manual.pdf"] <- "https://photos.labwrench.com/equipmentManuals/25381-8197.pdf"
urls["cegx_local_auto_bsExpress"] <- paste0(github,
    "cegx-ds/cegx_bsexpress_docker/04888f25496d3bc347d8d4d1b1310ba09c795a13/local_auto_bsExpress")
for (name in paste0(c("ATAC","RNA","OxBS"),"_processing.R"))
  urls[name] <- paste0(github,"estoyanova/EStoyanova_eLife_2021/4c2fa6c102e4f868fc91e0dcb0b8c7155b8f8712/",name)
for (id in c(11229741,4707072)) urls[paste0(id,".xml")] <-
    paste0("https://pmc-oa-opendata.s3.amazonaws.com/PMC",id,".1/PMC",id,".1.xml")
for (name in c("GSE271375","GSE271376","GSE74402","GPL31950"))
  urls[paste0(name,".soft")] <- paste0(geo,name,"&targ=self&view=full&form=text")
paths <- file.path(folder,names(urls))
public <- data.frame(url=unname(urls),file=names(urls),bytes=file.size(paths),sha256=vapply(paths,file_sha,""))
write_precise(public,file.path(tables,"public_sources.tsv"))

# 3. Record the precise laboratory releases used for the historical
# comparison. Gene reconstruction below reads the mapped BigWigs.
lab_sections <- unlist(lapply(c(26,61,78,81),function(n) {
  path <- Sys.glob(file.path(lab,"scripts/viz_sections",paste0("section_",n,"_*.R")))
  stopifnot(length(path)==1L)
  path
}))
direct <- c(file.path(work,"downloads/geo",paste0("GSE166423",c(".soft","_samples.soft","_RAW.tar"))),
     file.path(lab,c("data/tet_ko_gene_signal.tsv","scripts/preprocess_tet_ko_bigwig.R",
     "docs/results/section_22_26_tet_dnmt3a_mechanism.md","logs/a4/81_tet_mechanism.txt",
     paste0("plots/visualizations/tables/tet_ko_comparison_",c("summary","matched_genes"),".tsv"))),
     lab_sections,file.path(reference,"results/core",paste0(c("genes","atac","islands"),".tsv.gz")),
     file.path(reference,"investigations/development/results",c("frank_sites.tsv.gz","purkinje_files.tsv",
     "GSE166423_samples.tsv")),file.path(reference,"manifests/evoc_samples.tsv"),
     file.path(reference,"investigations",c("rna/tables/salmon_adult_adjusted_genes.tsv",
     "rna/tables/salmon_p12_adjusted_genes.tsv","perturbation_rna/results/sepp_gene_reference.tsv.gz",
     "long_genes/results/lab100_genes.tsv.gz","nuclear/results/lineage_timing_groups.parquet")))
report <- data.frame(path=direct,bytes=file.size(direct),sha256=vapply(direct,file_sha,""))
write_precise(report,file.path(tables,"input_hashes.tsv"))
cat(nrow(public),"published files and",nrow(report),"historical inputs confirmed in",tables,"\n")
