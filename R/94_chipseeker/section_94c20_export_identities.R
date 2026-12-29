# 94_chipseeker/section_94c20_export_identities.R
# Do individual called peaks, including shared windows, appear in the lab BED files?
# Unit    An original workbook row or a distinct copy of a repeated interval.
# Inputs  94c01 workbooks, fullpeak_summits exports and the P12 H3K27ac DPA run.
# Outputs 94_chipseeker/tables/{bed_matches.tsv,bed_keys.rds,bed_unmatched.tsv.gz,
#         p12_export.tsv,p12_export_keys.tsv.gz,matching_rules.tsv,chromosome_counts.tsv}.
# From research/R on EC2 in mariner_env run
# Rscript 94_chipseeker/section_94c20_export_identities.R

source("94_chipseeker/annotation_files.R")
exports <- file.path(lab,"workdir/Func_annotation_v2/subtracted_bedfiles/consensus")
assay <- "adult_ATAC"
name <- "261031_P12_K27ac_fullpeak"
prefix <- file.path(dpa,"early",name,name)
scripts <- c("ap_ml_diffbind.R","ap_ml_diffbind_peaklist.R","ap_ml_diffbind_peaklist_summits_false.R")

# 1. Compare literal field identities first, including repeated intervals.
# A label ending in .bed cannot establish how the start was encoded.
# Also compare the conversion from BED zero-based start to one-based.
read_bed <- function(path) {
  x <- data.table::fread(path,header=FALSE,select=1:3,data.table=FALSE)
  names(x) <- c("seqnames","start","end")
  x
}
copies <- function(id) {
  x <- data.table::data.table(id=id)
  x[,ordinal:=seq_len(.N),by=id]
  paste(id,x$ordinal,sep="@")
}
compare_file <- function(label,kind,direction,stem=label) {
  path <- file.path(exports,paste0(sub("_.*","",label),"_DPA"),"fullpeak_summits",
                    paste0(stem,"_",kind,"_",direction,".bed"))
  x <- read_assay("B",label)
  d <- x[x$cls==direction,]
  ids <- if (kind=="summit") window_key(d) else peak_key(d)
  y <- read_bed(path)
  raw <- window_key(y)
  corrected <- window_key(transform(y,start=start+1L))
  literal <- match(copies(ids),copies(raw))
  converted <- match(copies(ids),copies(corrected))
  unmatched <- which(!copies(raw) %in% copies(ids))
  summary <- data.frame(label,kind,direction,stem,path,
      sha256=digest::digest(path,file=TRUE,algo="sha256"),
      tests=nrow(d),exported=nrow(y),repeated=sum(duplicated(raw)),
      matched=sum(!is.na(literal)),same_order=sum(seq_along(literal)==literal,na.rm=TRUE),
      after_BED_conversion=sum(!is.na(converted)),only_export=length(unmatched),
      only_workbook=sum(is.na(literal)))
  list(summary=summary,identity=data.frame(row=d$row,id=ids,literal,converted),
       export=data.frame(row=seq_along(raw),id=raw,unmatched=seq_along(raw) %in% unmatched))
}
example <- compare_file(assay,"summit","up")
print(example$summary)
print(head(subset(example$identity,duplicated(id))))

# 2. Compare both classes for each mark at both ages, including the
# second name of the adult acetylation file. The v3 exports are an
# alternative H2AK119ub release with no matching full workbook.
all_files <- by_chromosome <- list()
for (label in later) {
  x <- read_assay("B",label)
  by_chromosome[[label]] <- as.data.frame(table(label=rep(label,nrow(x)),cls=x$cls,chr=x$seqnames))
  names_to_test <- label
  if (label=="adult_H2AK119ub") names_to_test <- c(label,"adult_H2AK119ub_v3")
  if (label=="adult_H3K27ac") names_to_test <- c(label,"K27ac")
  for (stem in names_to_test) for (kind in c("fullpeak","summit")) {
    if (stem=="K27ac" && kind=="summit") next
    for (direction in c("up","down")) {
      key <- paste(stem,kind,direction)
      all_files[[key]] <- if (key=="adult_ATAC summit up") example else
                             compare_file(label,kind,direction,stem)
    }
  }
}
summary <- do.call(rbind,lapply(all_files,"[[","summary"))
unmatched <- lapply(names(all_files),function(key) {
  f <- all_files[[key]]
  ids <- f$identity[is.na(f$identity$literal),c("row","id")]
  y <- f$export[f$export$unmatched,c("row","id")]
  rbind(data.frame(key=rep(key,nrow(ids)),source=rep("workbook",nrow(ids)),ids),
        data.frame(key=rep(key,nrow(y)),source=rep("BED",nrow(y)),y))
})
cat("Matches using the original field values\n")
print(summary[c("stem","kind","direction","exported","repeated","matched","after_BED_conversion")],
      row.names=FALSE)
saveRDS(all_files,file.path(table_dir,"bed_keys.rds"))
write_precise(summary,file.path(table_dir,"bed_matches.tsv"))
write_precise(do.call(rbind,unmatched),file.path(table_dir,"bed_unmatched.tsv.gz"))
chromosome_counts <- do.call(rbind,by_chromosome)
names(chromosome_counts)[4] <- "n"
print(subset(chromosome_counts,label=="adult_H2AK119ub" & chr=="chrX"))
write_precise(chromosome_counts,file.path(table_dir,"chromosome_counts.tsv"))

# 3. The P12 acetylation DPA run has one file named summits_400bp.bed.
# Here the BED start needs +1. Test full-peak and appended summit
# identities on the same file with both start conventions.
appended <- read.delim(paste0(prefix,"_diffbind_results_ap.txt"))
submitted <- read_bed(paste0(prefix,"_summits_400bp.bed"))
summits <- with(appended,paste0(Summit_Chr,":",Summit_Start,"-",Summit_End))
summits[is.na(appended$Summit_Chr)] <- NA_character_
id <- window_key(transform(submitted,start=start+1L))
record <- data.frame(submitted,width=submitted$end-submitted$start,
       full=match(id,peak_key(appended)),summit=match(id,summits),
       literal_full=match(window_key(submitted),peak_key(appended)),
       literal_summit=match(window_key(submitted),summits))
membership <- vapply(record[c("full","summit","literal_full","literal_summit")],
                       function(v) sum(!is.na(v)),integer(1))
test <- data.frame(bed=nrow(record),reports=nrow(appended),
       missing=sum(is.na(summits)),appended_401=sum(appended$Summit_End-appended$Summit_Start==400,na.rm=TRUE),
       bed_401=sum(record$width==401L),as.data.frame(t(membership)))
print(test)
print(head(record))
write_precise(test,file.path(table_dir,"p12_export.tsv"))
write_precise(record,file.path(table_dir,"p12_export_keys.tsv.gz"))

# 4. Inspect the stored programs without running them. Selection by
# first overlap and assignment to repeated indices have different tie
# rules. The latter keeps the last assignment to each repeated index.
rules <- lapply(scripts,function(script) {
  path <- file.path(dpa,script)
  code <- readLines(path,warn=FALSE)
  rule <- grep("^(hits|summit_idx) <- findOverlaps",code,value=TRUE)
  export <- grep("^export.bed",code,value=TRUE)
  retrieval <- grep("^summit_regions <-",code,value=TRUE)
  stopifnot(length(rule)==1L,length(export)==1L)
  data.frame(script,path,sha256=digest::digest(path,file=TRUE,algo="sha256"),
         choice=if (grepl('select="first"',rule,fixed=TRUE)) "first" else "last",
         assigns=rule,from=if (length(retrieval)) retrieval else "summits_gr",
         bed_export=trimws(export))
})
rules <- do.call(rbind,rules)
print(rules[c("script","choice","bed_export")])
write_precise(rules,file.path(table_dir,"matching_rules.tsv"))
cat("Saved checks for",nrow(summary),"BED exports and the P12 run in",table_dir,"\n")
