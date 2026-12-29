# 56_direction/section_56d_paired_bismark.R
# Which two strand observations contributed to each earlier bisulfite total?
# Unit: one Bismark strand record in a pilot, WGBS or TAB library.
# Inputs: 01e coverage, 45t public counts, 46d reciprocal intervals and 53f agreement.
# Outputs: 56_direction/<sample>.rds, tables/{counts,files}_{pilot,WGBS,TAB}.tsv
# Working directory: research/R
# Rscript 56_direction/section_56d_paired_bismark.R

suppressPackageStartupMessages(library(dplyr))
source("56_direction/strand_positions.R")
folder <- "56_direction"
tables <- file.path(folder,"tables")
pilot <- read.delim("01_measurements/tables/wgbs_samples.tsv")
meta <- read.delim("45_acquisition/tables/TAB_files.tsv")
rows <- read.delim("45_acquisition/tables/TAB_grid.tsv")
source_dir <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/acquisition")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. Preserve the technical order within each external subject. Four
# individual male pilot animals are kept separate from the 16 pools.
cohorts <- list(pilot=transmute(pilot,sample=sample_id,path=file,sha256,n_rows))
for (type in c("WGBS","TAB")) {
  chosen <- filter(meta,assay==type) %>% left_join(rows,by="gsm",relationship="one-to-one")
  stopifnot(all(chosen$assembly=="mm9"),all(chosen$sha256==chosen$source),
            all(chosen$technical %in% (if (type=="TAB") 1:2 else 0L)))
  cohorts[[type]] <- transmute(chosen,sample=gsm,path=file.path(source_dir,file),sha256,n_rows)
}
print(lapply(cohorts,function(d) d$sample))

# 2. The printed percentage validates the source columns but the
# integer numerator and denominator are the actual measurements.
read_library <- function(j,stage,dictionary) {
  input <- cohorts[[stage]][j, ]
  sample <- input$sample
  stopifnot(digest::digest(file=input$path,algo="sha256")==input$sha256)
  calls <- data.table::fread(input$path,header=FALSE,sep="\t",nThread=1L,showProgress=FALSE,
                 col.names=c("chrom","pos","end","rate","m","u"))
  stopifnot(nrow(calls)==input$n_rows,all(calls$end==calls$pos),min(calls$m,calls$u)>=0)
  grouped <- split(seq_len(nrow(calls)),calls$chrom)
  # Check all contigs. Only autosomes have a destination in the lab.
  for (idx in grouped) {
    total <- calls$m[idx]+calls$u[idx]
    pct <- 100*calls$m[idx]/total
    stopifnot(min(total)>0,all(abs(pct-calls$rate[idx])<=1e-7+1e-8*abs(pct)))
  }
  counts <- stats <- list()
  for (chr in autosomes) {
    index <- dictionary[[chr]]
    x <- calls[grouped[[chr]]]
    array <- strand_counts(x,index)
    # 3. At every represented dyad re-sum the strands and check that
    # both totals equal their independently produced 01e or 45t values.
    earlier <- collapsed_counts(chr,stage,sample,index$prior)
    used <- index$used
    restored <- array[used,1, ]+array[used,2, ]
    mismatch <- which(restored!=earlier,arr.ind=TRUE)
    if (nrow(mismatch)) stop(sample," ",chr," disagreement at row ",used[mismatch[1,1]])
    n <- array[, ,"n"]
    m <- array[, ,"m"]
    stopifnot(all(n>=m),sum(n)==sum(earlier[,2]))
    counts[[chr]] <- array
    stats[[chr]] <- data.frame(chrom=chr,cohort=stage,sample,rows=length(used),
              reverse_lift=sum(index$flip),plus=sum(n[,1]>0),minus=sum(n[,2]>0),
              reads=sum(n),modified=sum(m),both=sum(rowSums(n>0)==2),both3=sum(rowSums(n>=3)==2),
              max_depth=max(n))
  }
  path <- file.path(folder,paste0(sample,".rds"))
  saveRDS(counts,path)
  info <- data.frame(sample,sha256=digest::digest(file=path,algo="sha256"),bytes=file.size(path),source=input$sha256)
  quality <- bind_rows(stats)
  cat(stage,sample,sum(quality$both),"paired CpGs\n")
  list(file=info,stats=quality)
}
for (stage in names(cohorts)) {
  dictionary <- setNames(lapply(autosomes,strand_dictionary,pilot=stage=="pilot"),autosomes)
  parts <- parallel::mclapply(seq_len(nrow(cohorts[[stage]])),read_library,stage=stage,
                               dictionary=dictionary,mc.cores=workers,mc.preschedule=FALSE)
  bad <- which(!vapply(parts,is.list,TRUE))
  if (length(bad)) stop(cohorts[[stage]]$sample[bad[1]]," ",parts[[bad[1]]])
  records <- bind_rows(lapply(parts,"[[","file"))
  quality <- bind_rows(lapply(parts,"[[","stats"))
  write_precise(records,file.path(tables,paste0("files_",stage,".tsv")))
  write_precise(quality,file.path(tables,paste0("counts_",stage,".tsv")))
  cat("Saved",nrow(records),"libraries for",stage,"\n")
}
