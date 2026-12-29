# 54_biochemical_review/section_54b11b_cerebellar_files.R
# Which archived cerebellar data can identify the two strands of a particular CpG?
# Unit    One library in a public cerebellar release, plus one original compressed-file probe.
# Inputs  54b10a and 11a catalogues, Gabel and Beard workbooks, 56ga01, GEO records and Piccolo materials.
# Outputs tables/gabel_probe.tsv, gabel_rates.tsv, beard_libraries.tsv, beard_motifs.tsv, mellen.tsv and piccolo.tsv.
# From research/R in mariner_env run
# Rscript 54_biochemical_review/section_54b11b_cerebellar_files.R

suppressPackageStartupMessages(library(dplyr))
source("shared/geo_records.R")
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
copies <- file.path(work,"scratch/strand_biology")
directory <- file.path(work,"downloads/direction")
tables <- "54_biochemical_review/tables"
files <- read.delim(file.path(tables,"panel_files.tsv"))
archive <- read.delim(file.path(tables,"archive_hits.tsv"))
sra <- filter(archive,database=="sra") %>%
    transmute(gsm=sub(":.*","",title),study=accession,id)
panel_path <- function(name) {
  path <- file.path(copies,name)
  stopifnot(file_sha(path)==files$sha256[match(name,files$file)])
  path
}

# 1. The Gabel study has four old libraries in Table S1. Follow the
# sample names through 56ga01 to the public identifiers and file names.
gabel <- read.delim("56_gabel/tables/gabel_inputs.tsv") %>% filter(series=="GSE67292")
sample_ids <- read.delim("56_gabel/tables/workbook_rates.tsv") %>% filter(gsm %in% gabel$gsm)
statistics <- as.data.frame(readxl::read_excel(panel_path("gabel.xlsx"),
   sheet="Dnmt3a cKO_Bisulfite-seq_Reads",range="A4:H7",col_names=FALSE,.name_repair="minimal"))
names(statistics) <- c("sample","raw","mapped","CG","CH","CA","CT","CC")
unassigned <- anti_join(statistics,sample_ids,by="sample")
stopifnot(!nrow(unassigned))
gabel_rates <- left_join(statistics,select(sample_ids,-proportion),by="sample",relationship="one-to-one") %>%
   left_join(select(gabel,gsm,assembly,age,genotype,name),by="gsm",relationship="one-to-one") %>%
   left_join(sra,by="gsm",relationship="one-to-one")
print(select(gabel_rates,gsm,study,age,assembly,sample,CG,CH))

# 2. Revisit the 65,536 compressed bytes inspected before receiving
# the complete files. This prefix ends inside a record. Keep only
# complete rows and carry the final fragment's size separately.
probe <- file.path(copies,"gse67292.txt.gz")
stopifnot(file.size(probe)==65536L)
text <- tempfile()
errors <- tempfile()
status <- system2("gzip",c("-dc",shQuote(probe)),stdout=text,stderr=errors)
stopifnot(status==1L,any(grepl("unexpected end of file",readLines(errors))))
decoded <- readLines(text,warn=FALSE)
partial <- tail(decoded,1L)
complete <- head(decoded,-1L)
stopifnot(all(lengths(strsplit(complete,"\t",fixed=TRUE))==8L),
          length(strsplit(partial,"\t",fixed=TRUE)[[1]])<8L)
calls <- read.delim(text=complete,header=FALSE,
           col.names=c("chrom","base","position","context","motif","fraction","protected","total"))
stopifnot(all(calls$base %in% c("C","G")),all(calls$total>0L),
          all(calls$protected<=calls$total),all(calls$context=="CG"))
print(head(calls))
probe_counts <- calls %>% group_by(base) %>%
    summarise(rows=n(),one_call=sum(total==1L),maximum=max(total),
              protected=sum(protected),calls=sum(total),.groups="drop") %>%
    mutate(gsm="GSM1643932",compressed_prefix=file.size(probe),trailing_bytes=nchar(partial,type="bytes"))
print(probe_counts)

# 3. The Beard workbook contains library columns and aggregate motif
# rows. NN-C-G-N has two upstream and one downstream base, so its
# reverse complement refers to a different centering convention.
book <- as.data.frame(readxl::read_excel(panel_path("gse225372.xlsx"),.name_repair="minimal"))
libraries <- data.frame(label=names(book)[-1]) %>%
    tidyr::separate(label,into=c("assay","genotype","sex","tissue","mouse"),
                    sep="_",remove=FALSE)
motifs <- data.frame(sheet_row=seq_len(nrow(book))+1L,word=book$File) %>%
    mutate(length=nchar(word),is_5mer=grepl("^[ACGT]{2}C[ACGT]{2}$",word),
           is_NNCGN=grepl("^[ACGT]{2}CG[ACGT]$",word))
print(c(sheet_rows=nrow(book)+1L,sheet_columns=ncol(book)))
print(table(motifs$is_5mer,motifs$is_NNCGN))
# Check the two apparent WT identifiers against another study, without
# assuming that matching labels establish the biological donor's identity.
others <- geo_samples(file.path(directory,"GSE147898_family.soft.gz"))
registry <- data.frame(gsm=names(others),title=vapply(others,geo_field,"",field="title"))
registry <- filter(registry,grepl("_cb ",title,fixed=TRUE)) %>%
     mutate(mouse=sub("_.*","",title))
cerebellum <- filter(libraries,tissue=="Cerebellum") %>%
     left_join(registry,by="mouse",relationship="one-to-many")
print(cerebellum)

# 4. In the sorted granule series, separate the MethylC and oxBS
# reactions. A common replicate number need not imply the same animal.
sorted <- geo_samples(file.path(work,"retained/architecture/GSE95599.soft.gz"))
mellen <- data.frame(gsm=names(sorted),title=vapply(sorted,geo_field,"",field="title"),
      oxidation=vapply(sorted,function(x) {
        fields <- geo_values(x,"characteristics_ch1")
        sub("dna oxidation: ","",grep("^dna oxidation: ",fields,value=TRUE))
      },"")) %>% mutate(assay=sub(" .*","",title),replicate=sub(".*replica","",title)) %>%
    left_join(sra,by="gsm",relationship="one-to-one")
print(mellen)

# 5. A figure of aggregate protection cannot supply per-site counts.
# Look for a GEO or SRA study ID in the article and reporting form.
article <- xml2::read_xml(panel_path("e51449.xml"),options="NONET")
form <- xml2::read_xml(unzip(panel_path("e51449.docx"),files="word/document.xml",exdir=tempdir()),
                       options="NONET")
availability <- xml2::xml_find_all(article,"//sec[title='Data availability']")
stopifnot(length(availability)==1L)
texts <- c(article=xml2::xml_text(article),report=xml2::xml_text(form))
ids <- regmatches(texts,gregexpr("(GSE|GSM|SRP|SRX|PRJNA)[0-9]+",texts,perl=TRUE))
piccolo <- data.frame(source=names(texts),n=lengths(ids),
          accession=vapply(ids,paste,"",collapse=","),availability_sections=c(length(availability),NA))
print(piccolo)
write_precise(gabel_rates,file.path(tables,"gabel_rates.tsv"))
write_precise(probe_counts,file.path(tables,"gabel_probe.tsv"))
write_precise(cerebellum,file.path(tables,"beard_libraries.tsv"))
write_precise(motifs,file.path(tables,"beard_motifs.tsv"))
write_precise(mellen,file.path(tables,"mellen.tsv"))
write_precise(piccolo,file.path(tables,"piccolo.tsv"))
cat("Saved the archived checks in",tables,
    "\nA negative identifier search is limited to these two documents.\n")
