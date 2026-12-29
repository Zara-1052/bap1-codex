# 29_coding/section_29c15_block_profiles.R
# Which measurements can select and then independently evaluate two parts of the same long gene?
# Unit    An eligible 25 kb block in a library, separately by midpoint and endpoint count rule.
# Inputs  29c08 block positions, 29c12 counts and 29k02 H3K36me2 metadata.
# Outputs 29_coding/tables/ me1_within_initial profiles, design inputs and observed depth.
# From research/R in mariner_env run
# Rscript 29_coding/section_29c15_block_profiles.R

library(data.table)
setDTthreads(1L)
source("29_coding/block_measurements.R")
dir.create(within_out,recursive=TRUE,showWarnings=FALSE)
positions <- fread(file.path(study_tables,"me1_blocks_positions.tsv.gz"))
metadata <- fread("29_k36/tables/k36_metadata.tsv")
assays <- c("me1","early","adult","ac")
if (study_stage %in% c("all","ub")) assays <- c(assays,"ub")
if (study_stage %in% c("all","normal")) assays <- c(assays,"normal")
stopifnot(all(positions$eligible),all(diff(positions$block)>0L),all(positions$bp>=.8*block_width))
# The earlier model read a floating-point TSV after block averaging.
# Retain full precision in 29c08 and reproduce that read separately.
fields <- grep("^(adult_k36me2_|GC$|CG$|midpoint$|hidden$|unresolved$)",names(positions),value=TRUE)
positions[,(fields):=as.data.table(reparse_decimal(positions[,..fields]))]
statistics <- list()

# 29c15.1  Follow one high-quality H3K27me1 comparison ----
# Regional signal is fragments per kb per million qualifying
# fragments. Adding half a fragment is used only for the log
# response. The width cancels within one position but it matters
# for regional averages over unlike positions.
for (policy in c("map30","unique")) {
  d <- copy(positions)
  signal <- logs <- libraries <- list()
  for (assay in assays) {
    folder <- if (assay=="ub") within_out else study_tables
    path <- file.path(folder,paste0("me1_blocks_",assay,"_"))
    s <- fread(file.path(folder,paste0("coding_",assay,"_libraries.tsv")),na.strings="NA")
    depth <- fread(paste0(path,"validation.tsv"))
    q <- fread(paste0(path,"counts.tsv.gz"))[mode==policy]
    stopifnot(identical(s$key,depth$key),identical(s$sha256,depth$hash),all(s[[policy]]==depth[[policy]]),
              all(s$rep==rep(seq_len(nrow(s)/2L),2L)),identical(q$id,d$id),
              all(q$block==d$block & q$bp==d$bp))
    y <- as.matrix(q[,s$key,with=FALSE])
    signal[[assay]] <- sweep(y*1e9,2L,s[[policy]],"/")/d$bp
    logs[[assay]] <- historical_log(sweep((y+.5)*1e9,2L,s[[policy]],"/")/d$bp)
    libraries[[assay]] <- s
    if (assay=="me1") {
      print(head(cbind(q[,.(id,block,bp)],as.data.table(signal$me1)),2L))
      print(s[,.(key,rep,condition,age,sex,collection)])
    }
    for (i in seq_len(nrow(s))) for (area in c("all","interior")) {
      keep <- d$expressed & (area=="all" | d$internal)
      n <- y[keep,i]
      row <- data.table(mode=policy,assay=assay,area=area,n=length(n),nzero=sum(n==0),
                        mean=mean(n),median=median(n),p10=quantile(n,.1),p90=quantile(n,.9))
      row[,key:=s$key[i]]
      statistics[[length(statistics)+1L]] <- row
    }
  }

  # 29c15.2  Keep scaled H3K36 heights in their own units ----
  # All six registered pairs, including pair 4, contribute to
  # the sex-balanced partitions. Add one plotted unit before logging.
  s <- metadata[mark=="H3K36me2"][order(condition,rep)]
  s[,collection:=as.character(birth_YYMMDD)]
  s[,key:=track]
  stopifnot(all(s$rep==rep(1:6,2L)),all(s$sex==rep(c(rep("M",3),rep("F",3)),2)))
  signal$k36 <- as.matrix(d[,s$track,with=FALSE])
  logs$k36 <- historical_log(signal$k36+1)
  libraries$k36 <- s
  stopifnot(max(abs(group_change(logs$k36)-d$k36me2_change))<1e-7)

  # 29c15.3  Preserve all control means and complementary assignments ----
  for (label in names(logs)) {
    m <- logs[[label]]
    d[,(paste0(label,"_effect")):=group_change(m)]
    d[,(paste0(label,"_ctrl")):=rowMeans(m[,seq_len(ncol(m)/2L),drop=FALSE])]
    if (label %in% c("me1","early","adult")) for (half in names(halves)) {
      index <- halves[[half]]
      d[,(paste0(label,"_effect_",half)):=group_change(m[,index])]
      d[,(paste0(label,"_ctrl_",half)):=rowMeans(m[,index[1:2]])]
    }
  }
  d[,first:=ordinal==1L]
  d[,last:=ordinal==n_full]
  if (policy=="map30") write_precise(d,stage_name("me1_within","data",TRUE))
  saveRDS(list(blocks=d,signal=signal,logs=logs,samples=libraries),
          file.path(within_out,paste0("profiles_",study_stage,"_",policy,".rds")))
}
write_precise(rbindlist(statistics),stage_name("me1_within","depth"))
cat("Saved both count definitions for",length(assays),"paired assays plus H3K36me2 in",within_out,"\n")
