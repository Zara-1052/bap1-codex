# 56_gabel/section_56ga01_release.R
# Which cerebellar sources carry a Dnmt3a perturbation, and which are normal controls?
# Unit: one released CG table or one sample row from supplementary Table 1.
# Inputs: retained GSE67292 and GSE60062 SOFT records, six CG extracts and workbook.
# Outputs: 56_gabel/tables/gabel_inputs.tsv, workbook_rates.tsv and dataset_summary.tsv.
# Working directory: research/R
# Rscript 56_gabel/section_56ga01_release.R

suppressPackageStartupMessages(library(dplyr))
source("56_gabel/gabel_samples.R")
dir.create(gabel_tables,recursive=TRUE,showWarnings=FALSE)
supplement <- "https://pmc-oa-opendata.s3.amazonaws.com/PMC4480648.1/NIHMS664235-supplement-Supp_Table_S1.xlsx"
book <- file.path(gabel_directory,basename(supplement))
series_ids <- c("GSE67292","GSE60062")

# 1. Read each specific worksheet. The figure uses individual CG
# proportions in the four 10–11 week samples. The two 8-week tissue
# releases instead combine four listed mice without a mouse key.
print(readxl::excel_sheets(book))
sheet <- function(tab,range) as.data.frame(readxl::read_excel(book,sheet=tab,range=range,
                  col_names=FALSE,col_types="text",.name_repair="minimal"))
description <- sheet("Bisulfite-Seq_Dataset_Summary","A3:G10")
names(description) <- c("genotypes","organism","tissue","age","assay","accession","study")
print(description)
write_precise(description,file.path(gabel_tables,"dataset_summary.tsv"))
sparse <- sheet("Dnmt3a cKO_Bisulfite-seq_Reads","A4:H7")
pooled <- sheet("Wild-type_Bisulfite-Seq_Reads","A4:I11")
rates <- data.frame(gsm=rep(gabel_ids,c(1,1,1,1,4,4)),label=rep(gabel_labels,c(1,1,1,1,4,4)),
     row=c(4:7,4:11),sample=c(sparse[[1]],pooled[[1]]),
     proportion=as.numeric(c(sparse[[4]],pooled[[5]])))
stopifnot(identical(rates$proportion[1:4],c(.701453,.689863,.625684,.631580)),
          all(rates$proportion>=0 & rates$proportion<=1))
print(rates)
write_precise(rates,file.path(gabel_tables,"workbook_rates.tsv"))

# 2. Trace the actual series records to their CG archive. Keep
# genotype separate from the WT text in the floxed control title.
register <- function(series) {
  source <- file.path(gabel_directory,gabel_filename(series))
  samples <- geo_samples(source)
  stopifnot(length(samples)==if (series=="GSE67292") 4L else 2L)
  entries <- lapply(names(samples),function(gsm) {
    record <- samples[[gsm]]
    files <- sub("^[^ ]+ = ","",record[startsWith(record,"!Sample_supplementary_file_")])
    url <- files[grepl("_CG",files,fixed=TRUE)]
    stopifnot(length(url)==1L,startsWith(url,"ftp://ftp.ncbi.nlm.nih.gov/geo/samples/"),
        startsWith(basename(url),paste0(gsm,"_")),"Genome_build: mm9" %in% geo_values(record,"data_processing"))
    url <- sub("^ftp:","https:",url)
    characteristics <- geo_values(record,"characteristics_ch1")
    property <- function(key) {
      exact <- characteristics[startsWith(characteristics,key)]
      stopifnot(length(exact)==1L)
      substring(exact,nchar(key)+1L)
    }
    path <- file.path(gabel_directory,basename(url))
    probe <- gzfile(path,"rt")
    print(readLines(probe,n=3L))
    close(probe)
    data.frame(series,gsm,title=geo_field(record,"title"),age=property("age: "),
       genotype=property("genotype: "),assembly="mm9",url,name=basename(url),
       bytes=file.size(path),sha256=file_sha(path),metadata=gabel_series(series),hash_metadata=file_sha(source),
       paper=supplement,hash_paper=file_sha(book))
  })
  bind_rows(entries)
}
inputs <- bind_rows(lapply(series_ids,register))
expected <- c(paste0("Cerebellum_",rep(c("WT","cKO"),each=2),"_dnmt3a_BS-seq_",1:2),
              "Cerebellum_BS-seq","Cortex_BS-seq")
stopifnot(identical(inputs$gsm,gabel_ids),identical(inputs$title,expected),
       all(inputs$age==rep(c("10-11 weeks","8 weeks"),c(4,2))),
       all(inputs$genotype==rep(c("Dnmt3a flx/flx","Dnmt3a flx/flx Tg(Nes-cre)1Kln/J","wild type"),each=2)))
print(inputs[c("series","gsm","age","genotype","assembly")])
write_precise(inputs,file.path(gabel_tables,"gabel_inputs.tsv"))
cat(nrow(inputs),"sample files saved in the registry under",gabel_tables,"\n")
