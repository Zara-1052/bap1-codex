# 27_esc/section_27a_empty_vector.R
# Which GSE162739 samples test loss of BAP1 in E14 mouse stem cells?
# Unit: an archive run linked to a GEO sample, ChIP or input role,
# cell line, replicate and the direction of a contrast.
# Inputs: GSE162739 sample records and retained SRA and ENA manifests.
# Outputs: tables/sources/ with screened, excluded and paired records.
# Working directory: research/R
# Rscript 27_esc/section_27a_empty_vector.R

library(data.table)
library(xml2)
setDTthreads(1L)
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
root <- file.path(work,"retained/polycomb")
archive <- file.path(root,"conway")
geo <- file.path(root,"specificity/GSE162739_gsm.txt")
out <- "27_esc/tables/sources"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
read_pairs <- 2000000L

# 27a.1  Screen samples before using an assay name as a treatment label ----
# The first screen is deliberately broader than the final comparison.
# Keep unused samples so an independently examined profile can be traced.
lines <- readLines(geo,warn=FALSE)
records <- split(lines,cumsum(startsWith(lines,"^SAMPLE = ")))
extract_geo <- function(record) {
  field <- function(name) {
    prefix <- paste0("!Sample_",name," = ")
    substring(record[startsWith(record,prefix)],nchar(prefix)+1L)
  }
  name <- field("title")
  id <- field("geo_accession")
  eligible <- grepl("K36me2|K119Ub|K27me3|K27ac|input",name,ignore.case=TRUE) &
              !grepl("ISTMES",name,fixed=TRUE)
  if (!eligible) return(data.table(gsm=id,title=name,eligible=FALSE))
  relation <- field("relation")
  sample <- sub("^.*/(SAMN[0-9]+).*$","\\1",grep("^BioSample:",relation,value=TRUE))
  experiment <- sub("^.*term=(SRX[0-9]+).*$","\\1",grep("^SRA:",relation,value=TRUE))
  file <- sub("^.* = ","",record[startsWith(record,"!Sample_supplementary_file")])
  description <- field("description")
  traits <- field("characteristics_ch1")
  labels <- setNames(sub("^.*: ","",traits),sub(": .*$","",traits))
  stopifnot(length(file)==1L,length(sample)==1L,length(experiment)==1L,
            any(grepl("mm10",field("data_processing"),fixed=TRUE)))
  cbind(data.table(gsm=id,title=name,eligible=TRUE,sample_accession=sample,
       experiment_accession=experiment,file=file,ship_info=if(length(description)) description[1L] else NA_character_),
       as.data.table(as.list(labels)))
}
screen <- rbindlist(lapply(records,extract_geo),use.names=TRUE,fill=TRUE)
ena <- fread(file.path(archive,"ena.tsv"),integer64="double",na.strings=c("NA",""))
keys <- c("sample_accession","experiment_accession")
candidates <- screen[eligible==TRUE]
stopifnot(!anyDuplicated(candidates,by=keys))
unmatched <- candidates[!ena,on=keys]
write_precise(unmatched,file.path(out,"unmatched.tsv"))
sources <- merge(candidates,ena,by=keys,all.x=TRUE,sort=FALSE)
if (nrow(unmatched) || anyDuplicated(sources$run_accession)) {
  print(unmatched)
  stop("Check missing or reused archive runs")
}
write_precise(screen,file.path(out,"screen.tsv"))
write_precise(sources[,!c("eligible","ship_info")],file.path(out,"conway_sources.tsv"))
cat(nrow(screen),"GEO records,",nrow(sources),"candidate runs\n")
print(sources[,.(runs=.N,spots=sum(as.numeric(read_count))),by=.(library_strategy,library_layout)])

# 27a.2  Identify the experimental unit by the exact submitted name ----
# An empty-vector (EV) WT or KO culture has a single input and two IPs
# per mark. The two GSM submissions use different prefixes and case.
# Only the non-vector parental comparison has an additional input for ac.
cells <- data.table(cell=c("vec_wt","vec_ko","wt","clone1","clone2","rescued","c91s",
                           "aj","ajb","tcf","tcfb","pcl","pclb"),
   early=c("WT-plus-EV","BAP1-KO-plus-EV","WT","BAP1-KO-clone1","BAP1-KO-clone2",
           "BAP1-KO-plus-WT","BAP1-KO-plus-C91S","AEBP2/JARID2-KO","AEBP2/JARID2/BAP1-KO",
           "TcfKO","TcfBap1KO","PclKO","PclBap1KO"),
   late=c("WT-EV","Bap1KO-EV",rep(NA_character_,3L),"Bap1KO-WT","Bap1KO-C91S",rep(NA_character_,6L)))
cells[,origin:=fifelse(cell %in% c("tcf","tcfb","pcl","pclb"),"TCF2.2","E14")]
cells[,background:=fcase(cell %in% c("pcl","pclb"),"Pcl1-3",cell %in% c("aj","ajb"),"Aebp2+Jarid2",
                         default="reference")]
cells[,phase:=c(rep("first",5L),rep("rescue",2L),rep("cofactors",6L))]
pairing <- data.table(contrast=c("EV","rescue","clone1","clone2","AJ","TCF","PCL"),
                      first=c("vec_wt","rescued","wt","wt","aj","tcf","pcl"),
                      second=c("vec_ko","c91s","clone1","clone2","ajb","tcfb","pclb"))
cells[,test_side:=cell %in% pairing$second]
marks <- c(ub="H2AK119ub1",tri="H3K27me3",di="H3K36me2",ac="H3K27ac")
design <- function(row) {
  original <- row$early
  second <- row$late
  vector <- !is.na(second)
  parental <- row$cell %in% c("wt","clone1","clone2")
  input <- if (parental) "input.1" else if (row$origin=="TCF2.2") "Input-S2" else "input"
  titles <- list(input=paste(original,input,sep="-"))
  if (vector) titles$di <- paste0(second,"-H3K36me2-rep",1:2)
  for (mark in c("ub","tri")) {
    revised <- if (mark=="ub") "H2AK119Ub1" else marks[mark]
    text <- if(row$origin=="TCF2.2") revised else marks[mark]
    titles[[mark]] <- paste(original,text,sep="-")
    if (vector) titles[[mark]] <- c(titles[[mark]],paste(second,revised,"rep2",sep="-"))
  }
  if (parental) {
    titles$ac_input <- paste0(original,if (row$cell=="wt") "-input..2" else "-input.2")
    titles$ac <- paste(original,"H3K27ac",sep="-")
  }
  data.table(cell=row$cell,mark=rep(names(titles),lengths(titles)),
             rep=sequence(lengths(titles)),title=unlist(titles,use.names=FALSE))
}
print(design(cells[cell=="vec_wt"]))
expected <- rbindlist(lapply(seq_len(nrow(cells)),function(j)design(cells[j])))
expected[,step:=.I-1L]
missing <- expected[!sources,on="title"]
excluded <- sources[!expected,on="title"]
write_precise(excluded,file.path(out,"unused_candidates.tsv"))
if(nrow(missing)) {
  print(missing)
  stop("Missing series role")
}
chosen <- merge(expected,sources[,!"eligible"],by="title")
chosen <- merge(chosen,cells[,!c("early","late")],by="cell")[order(step)]
# The historical second text import treated the literal antibody label
# None as missing. Preserve the original string in conway_sources.tsv.
chosen[get("chip antibody")=="None", ("chip antibody"):=NA_character_]
stopifnot(nrow(chosen)==nrow(expected),!anyDuplicated(chosen$title),!anyDuplicated(chosen$gsm),
   !anyDuplicated(chosen$sample_accession),all(chosen$library_layout=="PAIRED"),
   all(chosen$library_source=="GENOMIC"),all(chosen$library_strategy=="ChIP-Seq"),
   min(chosen$read_count)>=read_pairs)

# 27a.3  Check identities against SRA, including input labels ----
# In GSM4958826 the free-text description conflicts with the submitted
# name. Keep that row and the original filenames alongside the sample type.
sra <- xml_find_all(read_xml(file.path(archive,"sra.xml")),"//EXPERIMENT_PACKAGE")
srr <- xml_attr(xml_find_first(sra,".//RUN"),"accession")
names(sra) <- srr
verify_sample <- function(r) {
  x <- sra[[match(r$run_accession,srr)]]
  run <- xml_find_first(x,".//RUN")
  tags <- xml_find_all(x,".//SAMPLE_ATTRIBUTE")
  a <- setNames(xml_text(xml_find_first(tags,"VALUE")),xml_text(xml_find_first(tags,"TAG")))
  raw <- sort(xml_attr(xml_find_all(run,".//SRAFile[@supertype='Original']"),"filename"))
  normalized <- xml_find_all(run,".//SRAFile[@semantic_name='SRA Normalized']")
  expected_label <- paste0(r$gsm,": ",r$title,"; Mus musculus; ChIP-Seq")
  antibody <- a[["chip antibody"]]
  matching <- if(r$mark %in% names(marks)) tolower(antibody)==tolower(marks[r$mark]) else antibody %in% c("missing","Input")
  ok <- c(xml_text(xml_find_first(x,"./EXPERIMENT/TITLE"))==expected_label,
      xml_attr(xml_find_first(x,"./EXPERIMENT"),"accession")==r$experiment_accession,
      xml_text(xml_find_first(x,".//SAMPLE_NAME/TAXON_ID"))=="10090",
      xml_text(xml_find_first(x,"./SAMPLE/IDENTIFIERS/EXTERNAL_ID[@namespace='BioSample']"))==r$sample_accession,
      xml_attr(run,"alias")==paste0(r$gsm,"_r1"),as.numeric(xml_attr(run,"total_spots"))==r$read_count,
      as.numeric(xml_attr(run,"total_bases"))==r$base_count,
      a[["source_name"]] %in% c("mESC","Mouse Embryonic Stem Cells"),grepl(a[["sample type"]],r$title,fixed=TRUE),
      matching,length(raw)==2L,endsWith(raw[1L],".1.fastq.gz"),
      raw[2L]==sub("[.]1[.]fastq[.]gz$",".2.fastq.gz",raw[1L]),
      length(normalized)==1L,xml_attr(normalized,"cluster")=="public")
  if (!all(ok)) {
    print(r)
    stop("Mismatched sample attributes at ",paste(which(!ok),collapse=", "))
  }
  data.table(archive=xml_attr(normalized,"url"),bytes=as.numeric(xml_attr(normalized,"size")),
    md5=xml_attr(normalized,"md5"),submission=sub("[.]1[.]fastq[.]gz$","",raw[1L]),
    antibody=antibody,tissue=a[["source_name"]],first_submission=startsWith(r$run_accession,"SRR132"))
}
libraries <- cbind(chosen,rbindlist(lapply(seq_len(nrow(chosen)),function(i)verify_sample(chosen[i]))))
stopifnot(!anyDuplicated(libraries$md5),all(libraries$archive==
    paste0("https://sra-pub-run-odp.s3.amazonaws.com/sra/",libraries$run_accession,"/",libraries$run_accession)))
print(libraries[gsm=="GSM4958826",.(gsm,title,submission,ship_info)])

# 27a.4  Assign exactly one input per library, including the inputs ----
libraries[,control:=fifelse(mark %in% c("ac","ac_input"),"ac_input","input")]
inputs <- libraries[mark %in% c("input","ac_input"),.(cell,control=mark,input_gsm=gsm)]
stopifnot(!anyDuplicated(inputs,by=c("cell","control")))
libraries[inputs,on=c("cell","control"),input_gsm:=i.input_gsm]
libraries[,control:=NULL]
stopifnot(!anyNA(libraries$input_gsm))
measured <- libraries[cell %in% c("vec_wt","vec_ko")]
stopifnot(identical(measured$step,0:13))
print(measured[,.(gsm,title,run_accession,input_gsm,rep)])
write_precise(libraries,file.path(out,"conway_libraries.tsv"))
write_precise(pairing,file.path(out,"conway_pairs.tsv"))
write_precise(measured,file.path(out,"empty_vector.tsv"))
cat(nrow(libraries),"planned profiles and",nrow(measured),"with retained EV data. Saved",out,"\n")
