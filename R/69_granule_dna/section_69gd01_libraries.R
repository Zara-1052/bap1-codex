# 69_granule_dna/section_69gd01_libraries.R
# What did the two granule preparations measure in each chemical assay?
# Unit    A technical lane of a BS or OxBS library at P7 or P21.
# Inputs  Retained GEO SOFT, SRA XML and ENA run table for GSE329502.
# Outputs 69_granule_dna/tables/{metadata,samples,sra_records,runs}.tsv.
# From research/R in mariner_env run   Rscript 69_granule_dna/section_69gd01_libraries.R

source("shared/geo_records.R")
source("shared/precision.R")
library(xml2)
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
input <- file.path(work,"downloads/granule_dna")
out <- "69_granule_dna/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
series <- "GSE329502"
samples <- paste0("GSM",9705183:9705186)
accessions <- paste0("SRR",38318573:38318580)
fields <- c("run_accession","sample_alias","experiment_accession","read_count",
            "base_count","fastq_bytes","fastq_md5","fastq_ftp")

# 1. The titles describe processed tracks. Establish the chemistry of
# the input reads from the treatment field before using those titles.
names_files <- c(paste0(series,".soft"),"sra.xml","ena.tsv")
paths <- file.path(input,names_files)
urls <- c(paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=",series,
                 "&targ=all&form=text&view=full"),
          paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=",
                 paste(accessions,collapse=","),"&retmode=xml"),
          paste0("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1459361",
                 "&result=read_run&fields=",paste(fields,collapse=",")))
metadata <- data.frame(file=names_files,url=urls,sha256=vapply(paths,file_sha,"",USE.NAMES=FALSE),
                       bytes=file.size(paths))
stopifnot(readLines(paths[1],n=1L)==paste("^SERIES =",series))
geo <- geo_samples(paths[1])
stopifnot(identical(names(geo),samples))
print(geo_values(geo[[1]],"characteristics_ch1"))
print(geo_field(geo[[1]],"title"))

# P7 is the experiment label. The preparation description allows P5–7.
# Both oxidation state and age are read independently of the accession.
sample_record <- function(gsm) {
  row <- geo[[gsm]]
  source <- geo_values(row,"characteristics_ch1")
  age <- sub("age: ","",source[startsWith(source,"age: ")],fixed=TRUE)
  cell <- c(P7="GCP",P21="GC")[[age]]
  treatment <- sub("treatment: ","",source[startsWith(source,"treatment: ")],fixed=TRUE)
  assay <- c("bisulfite-only"="BS","oxidation+bisulfite"="OxBS")[[treatment]]
  track <- c(BS="5hmC",OxBS="5mC")[[assay]]
  title <- geo_field(row,"title")
  processing <- geo_values(row,"data_processing")
  relation <- paste(geo_values(row,"relation"),collapse=" ")
  experiment <- regmatches(relation,gregexpr("SRX[0-9]+",relation))[[1]]
  url <- sub("ftp:","https:",geo_field(row,"supplementary_file_3"),fixed=TRUE)
  stopifnot(title==paste(cell,age,track,sep=", "),"tissue: Cerebellum" %in% source,
            "Assembly: mm10" %in% processing,any(grepl("oxBS-treated samples",processing,fixed=TRUE)),
            geo_field(row,"library_strategy")=="Bisulfite-Seq",
            startsWith(geo_field(row,"status"),"Public on "),length(experiment)==1L,
            endsWith(url,paste(gsm,age,cell,track,"CpG.bw",sep="_")))
  data.frame(gsm,stage=age,cell,channel=assay,treatment,title,experiment,track,track_url=url)
}
libraries <- do.call(rbind,lapply(samples,sample_record))
print(libraries[c("gsm","title","treatment","channel","experiment")])

# 2. A run query returns the experiment package, including both lanes.
# Inspect every returned record. Remove only records identical in every
# field, then require one row per accession. Any conflicting copy stops.
packages <- xml_find_all(read_xml(paths[2]),"//EXPERIMENT_PACKAGE")
read_experiment <- function(package) {
  experiment_node <- xml_find_first(package,"./EXPERIMENT")
  experiment <- xml_attr(experiment_node,"accession")
  title <- xml_text(xml_find_first(experiment_node,"./TITLE"))
  gsm <- regmatches(title,gregexpr("GSM[0-9]+",title))[[1]]
  lib <- xml_find_first(experiment_node,"./DESIGN/LIBRARY_DESCRIPTOR")
  name <- xml_text(xml_find_first(lib,"./LIBRARY_NAME"))
  stopifnot(length(gsm)==1L,length(xml_find_all(lib,"./LIBRARY_LAYOUT/PAIRED"))==1L,
            xml_text(xml_find_first(lib,"./LIBRARY_STRATEGY"))=="Bisulfite-Seq")
  read_run <- function(node) {
    run <- xml_attr(node,"accession")
    file <- xml_find_all(node,".//SRAFile[@semantic_name='SRA Normalized']")
    mates <- xml_find_all(node,".//SRAFile[@supertype='Original']")
    archive <- xml_attr(file,"url")
    stopifnot(length(file)==1L,length(mates)==2L,
              archive==paste0("https://sra-pub-run-odp.s3.amazonaws.com/sra/",run,"/",run))
    data.frame(gsm,experiment,name,run,spots=as.numeric(xml_attr(node,"total_spots")),
               bases=as.numeric(xml_attr(node,"total_bases")),archive,
               archive_bytes=as.numeric(xml_attr(file,"size")),md5=xml_attr(file,"md5"),
               original=paste(sort(xml_attr(mates,"filename")),collapse="|"))
  }
  do.call(rbind,lapply(xml_find_all(package,".//RUN"),read_run))
}
sra_records <- do.call(rbind,lapply(packages,read_experiment))
print(table(sra_records$run))
lanes <- unique(sra_records)
lanes <- lanes[order(lanes$run),]
conflicts <- lanes[duplicated(lanes$run) | duplicated(lanes$run,fromLast=TRUE),]
if (nrow(conflicts)) {
  print(conflicts)
  stop("Conflicting SRA run records")
}
stopifnot(identical(lanes$run,accessions),identical(lanes$gsm,rep(samples,each=2)),
          all(lanes$gsm==lanes$name))
for (gsm in samples) {
  pair <- lanes[lanes$gsm==gsm,]
  files <- unlist(strsplit(pair$original,"|",fixed=TRUE))
  lane <- sub("^.*_L(00[12])_R[12]_.*$","\\1",files)
  stopifnot(length(unique(pair$experiment))==1L,length(unique(sub("_L00[12]_.*$","",files)))==1L,
            identical(lane,rep(c("001","002"),each=2L)))
}

# 3. Join GEO to SRA on both IDs, then SRA to ENA by accession.
# Keep unmatched records visible before testing the expected multiplicity.
ena <- read.delim(paths[3],check.names=FALSE)
stopifnot(identical(names(ena),fields),!anyDuplicated(ena$run_accession))
known <- merge(libraries,lanes,by=c("gsm","experiment"),all=TRUE)
unmatched_libraries <- known[is.na(known$channel) | is.na(known$run),]
unmatched_runs <- setdiff(c(known$run,ena$run_accession),intersect(known$run,ena$run_accession))
if (nrow(unmatched_libraries) || length(unmatched_runs)) {
  print(unmatched_libraries)
  print(unmatched_runs)
  stop("Incomplete GEO, SRA or ENA join")
}
joined <- known[order(known$run),unique(c(names(libraries),names(lanes)))]
runs <- cbind(joined,ena[match(joined$run,ena$run_accession),])
runs$cycles <- runs$bases/(2*runs$spots)
stopifnot(nrow(runs)==8L,all(runs$gsm==runs$sample_alias),all(runs$experiment==runs$experiment_accession),
          all(runs$spots==runs$read_count),all(runs$bases==runs$base_count),all(runs$cycles==151L))
print(runs[c("gsm","stage","channel","run","spots","cycles")],row.names=FALSE)
print(aggregate(cbind(spots,archive_bytes)~channel,runs,sum))
write.table(metadata,file.path(out,"metadata.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write_precise(libraries,file.path(out,"samples.tsv"))
write_precise(sra_records,file.path(out,"sra_records.tsv"))
# Preserve the old manifest's decimal point in cycles. This exact file
# is an input to the checksum on each of the original block receipts.
manifest <- runs
manifest$cycles <- sprintf("%.1f",runs$cycles)
for (field in c("spots","bases","archive_bytes","base_count")) {
  manifest[[field]] <- sprintf("%.0f",manifest[[field]])
}
write.table(manifest,file.path(out,"runs.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
cat(sprintf("Saved %d lanes with %.0f paired spots to %s\n",nrow(runs),sum(runs$spots),out))
