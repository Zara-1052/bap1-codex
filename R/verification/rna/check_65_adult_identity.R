# Rscript verification/rna/check_65_adult_identity.R from research/R.
source("verification/rna/adult_histone_checks.R")
# 1. Date-only and date/genotype source assignments. The first script
# was not kept. The final comment and printed table specify its rule.
s <- read_adult("readcount_all_genotypes.tsv")
ref <- read_adult("readcount_identity.tsv",file.path(replay,"checks/results"))
check(s,ref[names(s)],"read-count assignment without genotype")
check(read_adult("readcount_identity.tsv"),read_adult("readcount_identity.tsv",review),
      "all alignment counts and competing candidates")
attempt <- readLines(file.path(study,"verify/logs/readcount_identity_attempt1.log"))
initial <- read.table(text=paste(attempt[2:32],collapse="\n"),header=TRUE,na.strings=c("None","NaN"))
check(s[c("mark","sid","count_assigned","n_candidates_in_range")],
      initial[c("mark","sid","count_assigned","n_candidates_in_range")],"logged earlier identities")
sheets <- read_adult("alternative_sheets.tsv")
for (file in c("sheet_versions_attempt1.log","sheet_versions.log")) {
  lines <- grep("^K",readLines(file.path(study,"verify/logs",file)),value=TRUE)
  z <- strsplit(lines,"\t")
  expected <- do.call(rbind,lapply(z,function(row) {
    count <- if (grepl("no Peaks",row[4])) NA_integer_ else as.integer(sub("/.*","",sub(".*: ","",row[4])))
    data.frame(sheet=row[1],modified=sub("modified ","",row[2]),n=as.integer(sub(" rows","",row[3])),count)
  }))
  field <- if (startsWith(file,"sheet_versions_attempt")) "initial_match" else "matched"
  observed <- do.call(rbind,lapply(split(sheets,sheets$sheet),function(d)
     data.frame(sheet=d$sheet[1],modified=d$modified[1],n=nrow(d),count=sum(d[[field]]))))
  check(observed,expected,file,key="sheet")
}
bad_rows <- read_adult("malformed.tsv",file.path(dirname(adult),"history"))
sample <- read.delim("65_histones/01_runs/early_ub/samples.tsv")
file <- sample$Peaks[sample$SampleID=="ctrl1"]
bad <- readLines(file,warn=FALSE)
check(data.frame(line=bad_rows$line),data.frame(line=which(endsWith(bad,"-"))-1L),"open P12 maxima")
failures <- read_adult("failed_comparisons.tsv",file.path(dirname(adult),"history"))
check(failures[c("original","revised")],data.frame(original=c(nrow(bad_rows),0,23,46),
        revised=c(0,1232,30,0)),"recovered early failures")

# 2. Verify the exact sample and source-line order against regenerated
# pandas draws and the original unrounded 154,000 saved rows.
sampled <- read_adult("sampled_peaks.tsv.gz")
manifest <- read_adult("peak_manifest.tsv")
for (mark in unique(manifest$mark)) {
  expected <- read_adult("sampled.tsv.gz",file.path(replay,mark))
  x <- sampled[sampled$mark==mark,]
  index <- match(paste(x$mark,x$sid),paste(manifest$mark,manifest$sid))
  x$n_all <- manifest$n_all[index]
  x$n_auto <- manifest$n_auto[index]
  check(x[names(expected)],expected,paste(mark,"recovered pandas sample"))
}
observed <- read_adult("sampled_heights.tsv.gz")
expected <- read_adult("peak_level.tsv.gz",audit)
check(observed[names(expected)],expected,"sample identity and every pileup")
for (file in c("library_checks","identity","class_summary","lab_public_map","mismatch_direction")) {
  path <- paste0(file,".tsv")
  check(read_adult(path),read_adult(path,audit),file)
}
m <- read_adult("me3_crosscheck.tsv")
ref <- read_adult("me3_identity.tsv","../investigations/ub_composition/other_assays/results")
check(m[c("lab_library","assigned_public","public_name")],
      data.frame(lab_library=ref$lab_library,assigned_public=ref$public_name,public_name=ref$public_name),
      "H3K27me3 Bowtie assignment",key="lab_library")

# 3. Compare every chr11/19 observation, including complete coverage,
# zero edges, region maxima and total peak area. Key by full interval.
x <- read_adult("peaks_chr11_19.tsv.gz")
ref <- read_adult("peaks_chr11_19.tsv.gz",review)
check(x[names(ref)],ref,"every verifier chr11 and chr19 peak",
      key=c("mark","sid","run","variant","chrom","start","end"))
for (file in c("identity_best","identity_chr11_19","variants_chr11_19","rederived_auditor_ranges","replicate_summary")) {
  path <- paste0(file,".tsv")
  x <- read_adult(path)
  id <- c("mark","sid",intersect(c("run","variant"),names(x)))
  check(x,read_adult(path,review),file,key=id)
}
x <- read_adult("replicate_peaks.tsv.gz")
for (path in list.files(review,pattern="^replicate_H.*[.]tsv$")) {
  ref <- read_adult(path,review)
  z <- x[x$mark==ref$mark[1] & x$sid==ref$sid[1],]
  check(z[names(ref)],ref,path,key=c("chrom","rs","re"))
}
evidence("identity")
