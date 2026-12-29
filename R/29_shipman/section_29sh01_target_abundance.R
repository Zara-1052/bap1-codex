# 29_shipman/section_29sh01_target_abundance.R
# Does an external experiment measure residual H3K36 ChIP signal after target depletion?
# Unit    a deposited mouse cell-line library and, where measured, its ChIP-Rx and mass spectrometry sample
# Inputs  two retained GEO sample descriptions and the antibody and quantitative supplements
# Outputs selected and excluded GEO records, reagent identifiers, abundance readings and source identities
# From research/R in mariner_env run
# Rscript 29_shipman/section_29sh01_target_abundance.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_shipman/tables"
source("29_reference/chip_sources.R")
archive <- file.path(study,"assay_controls")
library(readxl)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
sheets <- file.path(archive,paste0("13059_2024_3415_MOESM",c(3,4,6),"_ESM.xlsx"))
series <- c(243566L,274367L)
conditions <- c("Parental","QKO","QuiKO")
source_files <- file.path(series_dir,paste0("GSE",series,"_gsm.txt"))
marks <- c("H3K36me3","H3K36me2","H3K27me3","H3K9me3")

# 29sh01.1  Read the substance of each workbook before assigning a role ----
# The attachment numbers, embedded table labels and Excel tab names
# differ. Select the antibody catalog and two abundance measurements by
# their headings. A recorded zero and an unavailable value stay distinct.
catalog <- as.data.table(read_xlsx(sheets[1L],skip=1L))
print(catalog)
headers <- vapply(sheets[-1L],function(path)
  read_xlsx(path,n_max=2L,col_names=FALSE,.name_repair="minimal")[[1L]][2L],"")
stopifnot(identical(unname(headers),c("ChIP-Rx Values","Processed mass spectrometry data")),
     catalog[grepl("H3K36me3",Antibody),Identifier]=="RRID:AB_2615073, Cat # 61101")
read_measure <- function(path) {
  x <- as.data.table(read_xlsx(path,skip=2L,na="n/a",col_types=c("text",rep("numeric",3L))))
  stopifnot(identical(names(x),c("Sample","H3K36me1","H3K36me2","H3K36me3")),!anyDuplicated(x$Sample))
  x
}
mass_spec <- read_measure(sheets[3L])
chip_rx <- read_measure(sheets[2L])
unmatched_ms <- mass_spec[!chip_rx,on="Sample"]
unmatched_rx <- chip_rx[!mass_spec,on="Sample"]
cat("Supplement-only MS and ChIP-Rx rows",nrow(unmatched_ms),nrow(unmatched_rx),"\n")
abundance <- merge(mass_spec,chip_rx,by="Sample",all=TRUE,suffixes=c("_MS","_Rx"))
print(abundance[grepl("QuiKO|QKO|Parental",Sample),.(Sample,H3K36me2_MS,H3K36me3_MS,H3K36me3_Rx)])
write_precise(abundance,file.path(out,"published_measurements.tsv"))
write_precise(catalog,file.path(out,"antibodies.tsv"))

# 29sh01.2  Define the parental, quadruple and quintuple comparison ----
# GSE243566 contains the methyltransferase-loss ChIP experiment.
# GSE274367 supplies H3K27me3 and H3K9me3 CUT&RUN in corresponding
# cell lines. Match conditions across assays. Do not pair aliquots
# from the two studies by their replicate numbers.
chip <- "^C3H10T1-2_(Parental|NSD123_SETD2_QKO|NSD123_SETD2_ASH1L_QuiKO)_(H3K36me[23])_rep([123])$"
cleavage <- paste0("^C3H10T1-2_(Parental|NSD1-2-3-SETD2-QKO|NSD1-2-3-SETD2-ASH1L-QuiKO)",
                   "_CUTandRUN(?:_c1)?_(H3K(?:27|9)me3)_rep([12])$")
entry_table <- function(entry,accession) {
  gsm <- field(entry,"geo_accession")
  title <- field(entry,"title")
  first <- accession==243566L
  pattern <- if (first) chip else cleavage
  group <- regmatches(title,regexec(pattern,title,perl=TRUE))[[1L]]
  d <- data.table(gsm,title,series=accession,selected=length(group)>0L)
  if (!nrow(d) || !d$selected) return(d)
  condition <- sub("^.*[_-]","",group[2L])
  mark <- group[3L]
  replicate <- as.integer(group[4L])
  lines <- grep("^!Sample_characteristics_ch1 = .*antibody: ",entry,value=TRUE)
  reagent <- sub(".*antibody: ","",lines)
  files <- grep("^!Sample_supplementary_file.*[.]cpm[.]bw$",entry,value=TRUE)
  url <- sub("^ftp://","https://",sub("^[^=]+ = ","",files))
  if (length(url)!=1L || !grepl(gsm,url,fixed=TRUE) || !any(grepl("Assembly: mm10",entry,fixed=TRUE)) ||
      length(reagent)!=1L || !grepl(mark,reagent,fixed=TRUE)) {
    print(d)
    stop("Missing or ambiguous assay information")
  }
  link <- if (first) paste0("C3H10T1-2_",group[2L],"_rep",replicate) else NA_character_
  cbind(d,condition,mark,rep=replicate,reagent,url,Sample=link)
}
records <- rbindlist(lapply(seq_along(series),function(i)
   rbindlist(lapply(geo_samples(source_files[i]),entry_table,accession=series[i]),fill=TRUE)),fill=TRUE)
omitted <- records[selected==FALSE,.(gsm,title,series)]
profiles <- records[selected==TRUE,!c("selected")]
print(records[,.N,by=.(series,selected)])
stopifnot(nrow(profiles)==30L,!anyDuplicated(profiles$gsm),
          !anyDuplicated(profiles,by=c("condition","mark","rep")),
          setequal(conditions,profiles$condition),setequal(marks,profiles$mark),
          all(profiles[mark=="H3K36me3",reagent]=="H3K36me3 (Active Motif, 61101)"),
          all(profiles[mark=="H3K36me2",reagent]=="H3K36me2 (Cell Signaling, 2901)"))
write_precise(omitted,file.path(out,"omitted_titles.tsv"))

# 29sh01.3  Link two H3K36 marks to each abundance sample ----
# Keep the independent methylation states separate. Mass spectrometry
# reports zero for the quintuple H3K36me3 samples. A zero does not
# exclude a small residual amount below the method's detection limit.
unmatched_chip <- profiles[series==243566L][!abundance,on="Sample"]
if (nrow(unmatched_chip)) {
  print(unmatched_chip)
  stop("A selected ChIP observation lacks a published abundance row")
}
linked <- merge(profiles,abundance,by="Sample",all.x=TRUE,sort=FALSE)
stopifnot(nrow(linked)==30L,identical(profiles$gsm,linked$gsm),
          all(is.finite(linked$H3K36me3_MS)==(linked$series==243566L)))
print(linked[mark=="H3K36me3",.(gsm,Sample,H3K36me3_MS,H3K36me3_Rx)])
print(linked[,.N,by=.(condition,mark)])
write_precise(linked,file.path(out,"shipman_sources.tsv"))
paths <- c(sheets,source_files)
origins <- c(paste0("https://pmc-oa-opendata.s3.amazonaws.com/PMC11465688.1/",basename(sheets)),
             paste0("GSE",series))
manifest <- data.table(path=paths,source=origins,bytes=file.size(paths),sha256=fingerprint(paths))
write_precise(manifest,file.path(out,"study_files.tsv"))
cat("Saved selected libraries and original abundance measurements in",out,"\n")
