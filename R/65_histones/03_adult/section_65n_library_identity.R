# 65_histones/03_adult/section_65n_library_identity.R
# Which public library corresponds to each adult control and mutant peak file?
# Unit    One laboratory file and every same-date public candidate of that mark.
# Inputs  Adult DiffBind sheets, Bowtie 2 logs, 20a and 20c metadata,
#         65h2 H3K27me3 depths and retained realignment records.
# Outputs 65_histones/03_adult/tables/{sheets,alternative_sheets,libraries,
#         read_candidates,readcount_map,readcount_all_genotypes,script_evidence}.tsv.
# From research/R in mariner_env run
# Rscript 65_histones/03_adult/section_65n_library_identity.R

source("shared/precision.R")
out <- "65_histones/03_adult/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
sheet_dir <- "/data2/rs_256/workdir/DPA/samplesheets"
lab_logs <- "/data/rs_256/workdir/logs"
realigned <- "/data2/codex/work/retained"
assays <- c(H2AK119ub="K119ub",H3K27ac="K27ac",H3K27me3="K27me3")
public <- read.delim("20_fragments/tables/public_metadata.tsv")
depth <- read.delim("20_fragments/tables/public_depth.tsv")
cross <- read.delim("65_histones/02_crossmark/tables/libraries.tsv")
records <- "../investigations/ub_composition/other_assays/results/align_records"
data.table::setDTthreads(1L)

# 1. Do not lose the final unterminated CSV line. The v3 and peak-only
# sheets answer separate questions about availability of peak paths.
sheet <- function(path) {
  x <- read.csv(path,fileEncoding="UTF-8-BOM",colClasses="character")
  x[] <- lapply(x,trimws)
  x
}
read_adult <- function(mark) {
  file <- paste0(assays[[mark]],"samples_instance.csv")
  d <- sheet(file.path(sheet_dir,file))
  stopifnot(!anyDuplicated(d$SampleID),all(d$Factor==mark),all(file.exists(d$Peaks)))
  bam <- sub("_aligned_reads[.]bam$","",basename(d$bamReads))
  peak_name <- sub("_aligned_reads_treat[.]stringent[.]sort_subtracted[.]bed$","",basename(d$Peaks))
  bad <- bam!=peak_name | !grepl("^[0-9]{6}",bam)
  if (any(bad)) {print(d[bad,]); stop("Peak and alignment labels disagree")}
  data.frame(mark,source=file,sid=d$SampleID,cond=d$Condition,replicate=d$Replicate,
     lab_library=bam,date=format(as.Date(substr(bam,1,6),"%y%m%d"),"%Y-%m-%d"),
     bam=d$bamReads,peak_file=basename(d$Peaks),path=d$Peaks)
}
sheets <- do.call(rbind,lapply(names(assays),read_adult))
stopifnot(nrow(sheets)==30L,!anyDuplicated(sheets$path))
print(with(sheets,table(mark,cond)))
write_precise(sheets,file.path(out,"sheets.tsv"))
versions <- function(stem) {
  files <- list.files(sheet_dir,paste0("^",stem,"samples.*[.]csv$"),full.names=TRUE)
  files <- files[!grepl("P12",basename(files))]
  do.call(rbind,lapply(files,function(path) {
    d <- sheet(path)
    available <- "Peaks" %in% names(d)
    peak <- if (available) d$Peaks else NA_character_
    data.frame(sheet=basename(path),modified=format(file.mtime(path),"%Y-%m-%d",tz="UTC"),
       sid=d$SampleID,has_peak_column=available,path=peak,
       initial_match=peak %in% sheets$path,matched=if (available) peak %in% sheets$path else NA)
  }))
}
alternate <- do.call(rbind,lapply(assays,versions))
print(with(alternate,table(sheet,matched,useNA="ifany")))
write_precise(alternate,file.path(out,"alternative_sheets.tsv"))

# 2. One row per adult accession in original order. Keep the assay
# and collection date independent of the laboratory replicate suffix.
eligible <- grepl("^(H2AK119ub|H3K27ac|H3K27me3)Late",public$public_name)
m <- public[eligible,]
lib <- data.frame(mark=sub("Late.*","",m$public_name),run=m$run_accession,public_name=m$public_name,
      genotype=ifelse(grepl("Mut",m$public_name),"mut","ctrl"),date=m$collection_date,
      sex=m$sex,age=m$age,birth_date=m$birth_date,spots=m$spots)
stopifnot(nrow(lib)==30L,!anyDuplicated(lib$run))
lib$path <- file.path(realigned,"fragments",paste0(lib$run,".parquet"))
me3 <- lib$mark=="H3K27me3"
lib$path[me3] <- file.path(realigned,"polycomb/fragments",paste0(lib$run[me3],".parquet"))
lib$review_path <- lib$path
lib$review_path[me3] <- file.path(realigned,"opus/fragments_me3_adult",basename(lib$path[me3]))
stopifnot(all(file.exists(lib$path)),all(file.exists(lib$review_path)))
d <- depth[match(lib$run,depth$run),]
lib$all_pairs <- d$all_pairs
lib$proper <- d$proper
lib$autosomes <- d$autosomes
hash <- d$sha256
# The reviewer used a second set of me3 records. Require the same
# depths as the independently retained Polycomb records before joining.
for (i in which(me3)) {
  j <- jsonlite::read_json(file.path(records,paste0(lib$run[i],"_complete.json")))
  u <- cross[cross$accession==lib$run[i],]
  stopifnot(nrow(u)==1L,j$label==lib$public_name[i],j$proper==u$proper,
            j$all_pairs==u$all_pairs,j$autosomes==u$autosomes)
  lib$all_pairs[i] <- j$all_pairs
  lib$proper[i] <- j$proper
  lib$autosomes[i] <- j$autosomes
  hash[i] <- j$sha256
}
stopifnot(!anyNA(lib),!anyNA(hash))
lib$sha256 <- hash
write_precise(lib,file.path(out,"libraries.tsv"))

# 3. The Bowtie 2 input count cannot exceed the available public spots.
# Concordant alignments include unique and multiple matches.
bowtie_counts <- function(name) {
  log <- readLines(file.path(lab_logs,paste0(name,".bowtie2")),warn=FALSE)
  number <- function(pattern) {
    line <- grep(pattern,log,value=TRUE)
    if (length(line)!=1L) stop("Ambiguous count for ",name," with ",pattern)
    as.integer(sub(" .*","",trimws(line)))
  }
  data.frame(lab_input_pairs=number("^[0-9]+ reads; of these"),
    lab_concordant=number("aligned concordantly exactly 1 time")+
                   number("aligned concordantly >1 times"))
}
observed <- do.call(rbind,lapply(sheets$lab_library,bowtie_counts))
sheets <- cbind(sheets,observed)
candidates <- merge(sheets,lib,by=c("mark","date"),all=TRUE,sort=FALSE)
stopifnot(!anyNA(candidates$run),!anyNA(candidates$sid))
candidates <- candidates[order(match(candidates$lab_library,sheets$lab_library),
                               match(candidates$run,lib$run)),]
candidates$spot_ratio <- with(candidates,lab_input_pairs/spots)
candidates$plausible <- with(candidates,spot_ratio>.95 & spot_ratio<=1)
candidates$same_genotype <- with(candidates,cond==genotype)
candidates$proper_ratio <- with(candidates,proper/lab_concordant)
write_precise(candidates,file.path(out,"read_candidates.tsv"))
print(subset(candidates,mark=="H2AK119ub" & sid=="P51ctrl1",
             c(sid,run,public_name,spot_ratio,plausible,same_genotype,proper_ratio)))

# 4. The first attempt used date alone and left ambiguous cases.
# Restrict by the sheet genotype only for the second pass. Keep
# the alternative concordant-pair ranking across both genotypes.
one_file <- function(name,restrict) {
  all <- candidates[candidates$lab_library==name,]
  d <- if (restrict) all[all$same_genotype,] else all
  possible <- d[d$plausible,]
  winner <- if (nrow(possible)==1L) possible else d[NA_integer_,]
  ranked <- all[order(abs(all$proper_ratio-1)),]
  text <- function(label,ratio) paste(sprintf("%s:%.4f",label,ratio),collapse=";")
  data.frame(d[1,c("mark","sid","cond","lab_library","date","lab_input_pairs","lab_concordant")],
    candidates=text(d$public_name,d$spot_ratio),n_candidates_in_range=nrow(possible),
    proper_closest=ranked$public_name[1],proper_closest_ratio=ranked$proper_ratio[1],
    proper_next_ratio=ranked$proper_ratio[2],proper_all=text(ranked$public_name,ranked$proper_ratio),
    count_assigned=winner$public_name,count_assigned_run=winner$run,
    lab_input_over_spots=winner$spot_ratio,realigned_input_pairs=winner$all_pairs,
    realigned_proper=winner$proper,realigned_input_over_lab=winner$all_pairs/winner$lab_input_pairs,
    realigned_proper_over_lab_concordant=winner$proper_ratio)
}
first <- do.call(rbind,lapply(sheets$lab_library,one_file,restrict=FALSE))
assignment <- do.call(rbind,lapply(sheets$lab_library,one_file,restrict=TRUE))
print(table(first$n_candidates_in_range,assignment$n_candidates_in_range))
print(subset(assignment,proper_closest!=count_assigned,
             c(mark,sid,proper_closest,count_assigned,proper_closest_ratio,proper_next_ratio)))
write_precise(first,file.path(out,"readcount_all_genotypes.tsv"))
write_precise(assignment,file.path(out,"readcount_map.tsv"))
if (anyNA(assignment$count_assigned_run) || anyDuplicated(assignment$count_assigned_run)) {
  print(assignment); stop("Read counts do not give one assignment per library")
}

# 5. The scripts specify candidate processing settings. Save the
# lines naming the aligner, four peak branches and strict length cut.
# Pileups below test consistency with those classes, not command history.
extract <- function(path,pattern) {
  lines <- readLines(path,warn=FALSE)
  i <- grep(pattern,lines)
  data.frame(path,line=i,code=lines[i])
}
evidence <- rbind(
  extract("/data2/rs_256/workdir/integrated.sh","bowtie2 .*--|samtools view"),
  extract("/data2/rs_256/workdir/aligned.aug10/integrated.step2.sh",
          "outdirseac.*=|--outdir .outdirseac|filter_below|0[.]01 non stringent|samtools view -f"),
  extract("/home/ubuntu/cutruntools/filter_below.awk","120|< S2"),
  extract("/home/ubuntu/cutruntools/SEACR_1.1.sh","Field [456]|coord="))
write_precise(evidence,file.path(out,"script_evidence.tsv"))
cat("Saved",nrow(assignment),"adult links and",nrow(candidates),"candidates in",out,"\n")
