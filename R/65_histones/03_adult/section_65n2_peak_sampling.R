# 65_histones/03_adult/section_65n2_peak_sampling.R
# Which SEACR peaks define an independent test of fragment class?
# Unit    One original BED row, then one signal record after subtraction.
# Inputs  65n file list and the two 65a P12 calibration libraries.
# Outputs 65_histones/03_adult/tables/{peak_manifest.tsv,all_rows.tsv.gz,
#         sampled_peaks.tsv.gz,eligible_peaks.rds,calibration_peaks.tsv}.
# From research/R in mariner_env run
# Rscript 65_histones/03_adult/section_65n2_peak_sampling.R

source("shared/formats.R")
source("shared/precision.R")
out <- "65_histones/03_adult/tables"
sheets <- read.delim(file.path(out,"sheets.tsv"))
early <- read.delim("65_histones/01_runs/early_ub/samples.tsv")
calibration <- subset(early,SampleID %in% c("ctrl1","mut3"))
autosomes <- paste0("chr",1:19)
np <- reticulate::import("numpy",convert=FALSE)
builtins <- reticulate::import_builtins(convert=FALSE)
data.table::setDTthreads(1L)

# 1. Subtracting a blacklist can split one peak while repeating
# columns 4–6. Count pieces before selecting the first occurrence.
# Keep a copy of the raw BED with the zero-based source line.
read_seacr <- function(path,mark,sid) {
  d <- data.table::fread(path,header=FALSE,sep="\t",data.table=FALSE,
             col.names=c("chrom","start","end","auc","maxsig","maxreg"))
  d$line <- seq_len(nrow(d))-1L
  d$mark <- mark
  d$sid <- sid
  # The two numeric columns remain part of the key even for ties.
  group <- data.table::as.data.table(d[c("chrom","auc","maxsig","maxreg")])
  group[,c("n_pieces","first_line"):=list(.N,min(.I)-1L),by=c("chrom","auc","maxsig","maxreg")]
  d$n_pieces <- group$n_pieces
  d$first <- d$line==group$first_line
  d$autosomal <- d$chrom %in% autosomes

  # SEACR 1.1 can leave the second coordinate empty when merging
  # blocks. Use the reported first base as the test interval then.
  valid <- grepl("^chr[^:]+:[0-9]+-[0-9]*$",d$maxreg)
  d$open_end <- endsWith(d$maxreg,"-")
  d$rs <- as.integer(sub("-.*","",sub("^.*:","",d$maxreg)))
  d$re <- as.integer(sub("^.*-","",d$maxreg))
  d$re[d$open_end] <- d$rs[d$open_end]+1L
  bad <- !valid | sub(":.*","",d$maxreg)!=d$chrom | d$rs>=d$re |
         d$maxsig!=round(d$maxsig) | d$auc!=round(d$auc)
  if (anyNA(d) || any(bad)) {print(head(d[bad | !complete.cases(d),])); stop(path)}
  d
}

# 2. Sample 500 distinct autosomal records without replacement.
# The text digest supplies the same unsigned 32-bit integer that
# pandas gave NumPy RandomState. It does not use R's set.seed().
# Save both draw order and the sorted order that was scored.
draw_peaks <- function(d,seed_text) {
  eligible <- subset(d,autosomal & first)
  seed <- substr(digest::digest(seed_text,algo="sha256",serialize=FALSE),1L,8L)
  rng <- np$random$RandomState(builtins$int(seed,16L))
  n <- min(500L,nrow(eligible))
  j <- as.integer(array_from_file(rng$choice(nrow(eligible),size=as.integer(n),replace=FALSE)))
  sample <- eligible[j+1L,]
  sample$autosomal_index <- j
  sample$draw <- seq_along(j)
  sample$seed_hex <- seed
  sample <- sample[order(sample$chrom,sample$start,method="radix"),]
  sample$score_order <- seq_len(nrow(sample))
  stopifnot(!anyDuplicated(sample$line))
  sample
}
first <- read_seacr(sheets$path[1],sheets$mark[1],sheets$sid[1])
example <- draw_peaks(first,paste0(sheets$mark[1],sheets$sid[1]))
print(head(example[c("chrom","start","end","maxreg","rs","re","maxsig","draw","line")]))
print(head(subset(first,open_end)))

# 3. Save the unsampled population too. Chromosomes 11 and 19 will
# give an alternative assignment that uses every eligible record.
summaries <- function(d) {
  chosen <- d$first & d$autosomal
  data.frame(mark=d$mark[1],sid=d$sid[1],n_all=nrow(d),n_auto=sum(chosen),
    n_split=sum(chosen & d$n_pieces>1L),open_end=sum(chosen & d$open_end),
    n_chr11_19=sum(chosen & d$chrom %in% c("chr11","chr19")))
}
rows <- lapply(seq_len(nrow(sheets)),function(i)
  read_seacr(sheets$path[i],sheets$mark[i],sheets$sid[i]))
manifest <- do.call(rbind,lapply(rows,summaries))
sampled <- do.call(rbind,lapply(rows,function(d)
  draw_peaks(d,paste0(d$mark[1],d$sid[1]))))
manifest$sampled_split <- vapply(seq_len(nrow(sheets)),function(i)
  sum(sampled$mark==sheets$mark[i] & sampled$sid==sheets$sid[i] & sampled$n_pieces>1L),integer(1))
print(aggregate(cbind(n_all,n_auto,n_split,open_end,n_chr11_19)~mark,manifest,sum))
all_rows <- do.call(rbind,rows)
write_precise(manifest,file.path(out,"peak_manifest.tsv"))
write_precise(all_rows,file.path(out,"all_rows.tsv.gz"))
write_precise(sampled,file.path(out,"sampled_peaks.tsv.gz"))
eligible <- lapply(rows,function(d) subset(d,first & autosomal))
names(eligible) <- paste(sheets$mark,sheets$sid,sep="_")
saveRDS(eligible,file.path(out,"eligible_peaks.rds"))

# 4. Calibration used the first 300 rows after sorting a 500-row
# sample. Its seed and interval differ from the earlier P12 check.
calibration_peaks <- do.call(rbind,lapply(seq_len(nrow(calibration)),function(i) {
  name <- calibration$SampleID[i]
  d <- read_seacr(calibration$Peaks[i],"P12_H2AK119ub",name)
  draw_peaks(d,paste0("calib",name))
}))
calibration_peaks$tested <- calibration_peaks$score_order<=300L
write_precise(calibration_peaks,file.path(out,"calibration_peaks.tsv"))
cat("Saved",nrow(sampled),"draws and",sum(calibration_peaks$tested),"calibration regions in",out,"\n")
