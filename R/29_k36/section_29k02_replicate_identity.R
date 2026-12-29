# 29_k36/section_29k02_replicate_identity.R
# Do the H3K36me2 and H3K36me3 measurement columns refer to the same twelve animals?
# Unit    A laboratory sample ID, corrected animal tag and delivered track.
# Inputs  02c physical track labels, original workbook, DiffBind sheets and 29k01 columns.
# Outputs 29_k36/tables/ k36_metadata.tsv and input receipts.
# From research/R in mariner_env run
# Rscript 29_k36/section_29k02_replicate_identity.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_regions.R")
out <- "29_k36/tables"
records <- Sys.getenv("BAP1_WORK","/data2/codex/work")
workbook <- file.path(records,"downloads/lab_records/F0AGU51MFU1.xlsx")
assays <- c("H3K36me3","H3K36me2")
sheets <- file.path("/data2/rs_256/workdir/DPA/samplesheets",paste0("260221_",assays,".csv"))
metadata <- fread("02_chromatin_signals/tables/k36_to_pools.tsv")
tracks <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")
counts <- readRDS(file.path(out,"count_tables.rds"))
stopifnot(length(readxl::excel_sheets(workbook))==2L)
cat("Workbook digest",fingerprint(workbook),"\n")

# 29k02.1  Compare the preparation rows with each delivered identifier ----
# The first tab title says K37. Use the reagent and biological sample
# rows, which agree on K36. The delivered index of H3K36me3 is 36
# higher than the preparation index. Sex and birth group are pairing
# variables, not evidence that these are twelve independent preparations.
sheets_by_mark <- list()
for (i in 1:2) {
  assay <- assays[i]
  raw <- as.matrix(readxl::read_excel(workbook,sheet=i,range=c("A1:M172","A1:M62")[i],
            col_names=FALSE,col_types="text",.name_repair="minimal"))
  tag_row <- c(87L,3L)[i]+0:11
  label_row <- c(101L,17L)[i]+0:11
  reagent <- c(171L,61L)[i]
  first <- c(9L,10L)[i]
  traits <- raw[tag_row,first+0:3]
  label <- raw[label_row,5]
  planned <- raw[label_row,3]
  run_sheet <- fread(sheets[i])
  condition <- run_sheet$Condition
  replicate <- run_sheet$Replicate
  sample <- c(14L,1L)[i]+0:11
  title <- basename(run_sheet$bamReads)
  filename <- sub(".*_Math1_((ctrl|mut)[0-9]+)_H3.*","\\1",title)
  delivered <- as.integer(sub(".*_index_([0-9]+)_.*","\\1",title))
  difference <- delivered-as.integer(sub("index ","",planned))
  mark <- paste0("k36me",c(3L,2L)[i])
  id <- paste0("adult_",mark,"_",condition,"_main_",replicate)
  mapped <- tracks[match(id,track)]
  animals <- metadata[match(id,track)]
  stopifnot(all(raw[label_row,6]==assay),all(raw[label_row,4]=="Bap1 Math1"),
    raw[reagent,2]==paste0(assay," (AM)"),raw[reagent+1,2]=="H3K4me3 (CST)",
    raw[tag_row[1]+1L,3]==paste("C&R",assay),all(run_sheet$Factor==assay),
    all(label==paste0(condition,replicate)),all(label==gsub(" ","",traits[,2],fixed=TRUE)),
    all(run_sheet$SampleID==paste0("S",sample,label)),all(animals$tag==as.integer(traits[,3])),
    all(animals$sex==traits[,1]),all(format(as.Date(animals$dob),"%y%m%d")==traits[,4]),
    all(difference==c(36L,0L)[i]),all(mapped$relative==paste0("sorted_",title,"_norm_rnorm.bw")),
    all(file.exists(mapped$path)),all(animals$mismatch==(filename!=label)),
    all(tail(names(counts[[mark]]),12L)==run_sheet$SampleID))
  sheets_by_mark[[assay]] <- data.table(mark=assay,dba_id=run_sheet$SampleID,sex=traits[,1],
    tag=as.integer(traits[,3]),birth_YYMMDD=as.integer(traits[,4]),condition,rep=replicate,sheet=i,
    tag_row,label_row,antibody_label=raw[reagent,2],planned_index=planned,delivered_index=delivered,
    offset=difference,filename_label=filename,filename_conflict=filename!=label,
    track=id,plot=mapped$relative,BAM_present=file.exists(run_sheet$bamReads),
    original_SEACR_present=file.exists(run_sheet$Peaks))
}

# 29k02.2  Keep the exceptional name visible ----
# The me2 S8 file says ctrl4. The workbook and sample sheet agree
# on mut4, and chapter 02c independently checked the donor and marker
# evidence. Previous five-pair analyses deliberately left this pair out.
assigned <- rbindlist(sheets_by_mark)
print(assigned[filename_conflict==TRUE])
print(assigned[,.N,by=.(mark,condition,sex)])
stopifnot(uniqueN(assigned$tag)==12L,
          all(assigned[,uniqueN(birth_YYMMDD),by=.(mark,rep)]$V1==1L),
          all(assigned[,uniqueN(paste(sex,birth_YYMMDD,condition,rep)),by=tag]$V1==1L))
write_precise(assigned,file.path(out,"k36_metadata.tsv"))
other <- sort(Sys.glob("/data/rs_256/workdir/logs/260117*H3K36*.bowtie2"))
receipt <- fread(file.path(out,"count_files.tsv"))
inputs <- c(sheets,other,receipt$path,file.path(records,"retained/polycomb/k36me3_dba.tsv.gz"))
write_precise(data.table(path=inputs,sha256=fingerprint(inputs)),file.path(out,"k36_input_files.tsv"))
cat("Saved library identities in",out,"\n")
