# 65_histones/02_crossmark/section_65h2_adult_libraries.R
# Which adult libraries contribute to the contrasts, and could the
# two assays have sampled the same animals?
# Unit    One public accession or laboratory sample sheet row.
# Inputs  20a metadata, 20b ATAC counts and 64a names, 20 public depths,
#         retained H3K27me3 alignment records and three laboratory sheets.
# Outputs 65_histones/02_crossmark/tables/{libraries,lab_sheets,
#         shared_dates,me3_sources}.tsv and unmatched_sheet.tsv.
# From research/R in mariner_env run
# Rscript 65_histones/02_crossmark/section_65h2_adult_libraries.R

source("shared/precision.R")
out <- "65_histones/02_crossmark/tables"
records <- "../investigations/polycomb/results"
retained <- "/data2/codex/work/retained"
folder <- "/data2/rs_256/workdir/DPA/samplesheets"
public <- read.delim("20_fragments/tables/public_metadata.tsv")
depth <- read.delim("20_fragments/tables/public_depth.tsv")
atac <- read.delim("64_atac/tables/libraries.tsv")

# 1. The audit used the public run order for histones and the
# aligned library order for accessibility. ATAC controls come first.
histones <- subset(public,grepl("^H3K27(ac|me3)Late",public_name))
accession <- c(histones$run_accession,atac$accession)
stopifnot(!anyDuplicated(public$run_accession),!anyDuplicated(accession))
m <- public[match(accession,public$run_accession),]
stopifnot(!anyNA(m$run_accession),identical(m$public_name,c(histones$public_name,atac$library)))
lib <- data.frame(sample=m$public_name,mark=sub("Late.*|ctrl.*|mut.*","",m$public_name),
    accession,genotype=ifelse(grepl("mut",m$public_name,ignore.case=TRUE),"mut","ctrl"),
    date=m$collection_date,sex=m$sex,birth_date=m$birth_date,age=m$age)
balance <- with(lib,table(mark,genotype))
print(balance)
stopifnot(all(balance==c(6,5,4,6,5,4)))
lib$path <- file.path(retained,"fragments",paste0(accession,".parquet"))
is_me3 <- lib$mark=="H3K27me3"
lib$path[is_me3] <- file.path(retained,"polycomb/fragments",paste0(accession[is_me3],".parquet"))
lib$path[lib$mark=="ATAC"] <- atac$fragments
stopifnot(all(file.exists(lib$path)))

# 2. Full alignment depth, eligible autosomal pairs and peak sums
# differ. Keep all three. Only the second enters the depth reference.
sizes <- function(i) {
  sample <- lib$sample[i]
  run <- lib$accession[i]
  if (lib$mark[i]=="H3K27ac") {
    d <- depth[depth$run==run,]
    stopifnot(nrow(d)==1L,d$sample==sample)
  } else if (lib$mark[i]=="H3K27me3") {
    d <- as.data.frame(jsonlite::read_json(file.path(records,paste0(run,"_aligned.json"))))
    stopifnot(d$accession==run,d$label==sample)
  } else {
    d <- read.delim(file.path("20_fragments/tables/bam_counts",paste0(sample,".tsv")))
    stopifnot(d$sample==sample)
    # The original audit did not import the ATAC sex-chromosome counts.
    d$sex_x <- d$sex_y <- NA_integer_
  }
  d[c("all_pairs","proper","autosomes","sex_x","sex_y")]
}
lib <- cbind(lib,do.call(rbind,lapply(seq_len(nrow(lib)),sizes)))
write_precise(lib,file.path(out,"libraries.tsv"))

# A later review questioned whether one of the two retained directories
# lacked LateCtrl1. Test current presence and byte identity independently.
copies <- lib[is_me3,c("sample","accession","path")]
copies$alternate <- file.path(retained,"opus/fragments_me3_adult",basename(copies$path))
copies$exists <- file.exists(copies$alternate)
copies$sha256 <- vapply(copies$path,digest::digest,character(1),algo="sha256",file=TRUE)
copies$alternate_sha256 <- NA_character_
copies$alternate_sha256[copies$exists] <- vapply(copies$alternate[copies$exists],
  digest::digest,character(1),algo="sha256",file=TRUE)
copies$identical <- copies$sha256==copies$alternate_sha256
print(copies[c("sample","exists","identical")])
write_precise(copies,file.path(out,"me3_sources.tsv"))

# 3. Match design cells by date and genotype. Replicate labels in the
# sheets differ by mark. A date shared by two controls does not tell
# which animal gave which library. Keep every compatible candidate.
lab_sheet <- function(file) {
  x <- read.csv(file.path(folder,file),fileEncoding="UTF-8-BOM")
  stamp <- sub("^sorted_","",basename(x$bamReads))
  x$date <- as.character(as.Date(substr(stamp,1,6),"%y%m%d"))
  names(x)[match(c("Factor","Condition"),names(x))] <- c("mark","genotype")
  x$sheet <- file
  x
}
sheets <- rbind(lab_sheet("K27me3samples_instance_peaksonly.csv"),
                lab_sheet("K27acsamples_instance_peaksonly.csv"),
                lab_sheet("ATAC_instance_peakonly.csv"))
keys <- c("mark","date","genotype")
design <- merge(sheets,lib,by=keys,all=TRUE)
unmatched <- subset(design,is.na(sample) | is.na(SampleID))
write_precise(unmatched,file.path(out,"unmatched_sheet.tsv"))
if (nrow(unmatched)>0L) {print(head(unmatched)); stop("Missing sheet or public cell")}
cells <- function(x) with(x,table(mark,date,genotype))
stopifnot(identical(cells(sheets),cells(lib)))
design$candidates <- ave(seq_len(nrow(design)),design$mark,design$SampleID,FUN=length)
write_precise(design,file.path(out,"lab_sheets.tsv"))

# A distinct comparison joins the two public marks by date and genotype.
# Birth dates and sex can rule out some links. Even identical metadata
# cannot establish that two libraries came from the same nuclei.
common <- merge(subset(lib,mark=="H3K27ac"),subset(lib,mark=="H3K27me3"),
                by=c("date","genotype"),all=TRUE,suffixes=c("_ac","_me3"))
common$match_birth <- with(common,birth_date_ac==birth_date_me3)
common$match_sex <- with(common,sex_ac==sex_me3)
common$match_age <- with(common,age_ac==age_me3)
print(common[c("date","sample_ac","sample_me3","match_birth","match_sex","match_age")])
write_precise(common,file.path(out,"shared_dates.tsv"))
cat("Saved",nrow(lib),"libraries and all candidate links in",out,"\n")
