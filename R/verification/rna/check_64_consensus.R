# Rscript verification/rna/check_64_consensus.R from research/R after replay_64_provenance.py
source("verification/rna/atac_checks.R")
source("64_atac/peak_intervals.R")
out <- "64_atac/consensus"
replay <- "verification/rna/iterations/64_provenance"
log64 <- function(name) trimws(readLines(file.path(study64,"verify/logs",paste0(name,".log"))))
checks <- list()
read_trial <- function(file,names=bed_fields) {
  x <- data.table::fread(file.path(replay,file),header=FALSE,sep="\t",data.table=FALSE,nThread=1L)
  stopifnot(ncol(x)==length(names))
  setNames(x,names)
}
compare_intervals <- function(x,y,name) compare_sheet(x,y,name,key=bed_fields,atol=0,rtol=0)
checks$macs <- compare64("peak_files.tsv",audit64,atol=0,rtol=0)
rebuilt <- read64("rebuilt_ctrl2.tsv.gz")
expected <- read_trial("ctrl2_rebuilt_subtracted.bed.gz",names(rebuilt))
checks$ctrl2 <- compare_sheet(rebuilt,expected,"all ten reconstructed narrowPeak fields",key=c(bed_fields,"name"))
copies <- read64("copy_identity.tsv")
stopifnot(all(copies$same_coordinates_and_names),all(copies$byte_identical[copies$library!="ATACctrl2"]))
deposited <- read_bed(copies$copy[copies$library=="ATACctrl2"],with_name=TRUE)
checks$raw <- compare_sheet(rebuilt[names(deposited)],deposited,"deposited Ctr2 identities",key=c(bed_fields,"name"))
s <- read64("macs_support.tsv")
a <- subset(s,library=="ATACctrl1")
stopifnot(a$partial==69228L,a$whole==69227L,a$whole_matches==69227L)
unions <- readRDS(file.path(out,"trials.rds"))
extent <- read64("extent.tsv.gz",out)
y <- read64("extent.tsv.gz",replay)
checks$extent <- compare_intervals(extent,setNames(y,names(extent)),"all twelve merged intervals and file support")
for (i in seq_along(unions$candidates)) {
  file <- if (i<=4) paste0("candidate_",i-1L,".tsv.gz") else "diffbind_like_minOverlap2.bed.gz"
  label <- names(unions$candidates)[i]
  checks[[label]] <- compare_intervals(unions$candidates[[i]],read_trial(file),label)
}
sheets <- c(ctrl="ctrl_all",without_ctrl2="ctrl_no_ctrl2",mut="mut_all")
for (definition in names(sheets)) {
  lab <- read_trial(paste0("methods_",sheets[[definition]],".bed.gz"))
  rebuilt <- subset(unions$by_condition[[definition]],end-start>=150L)
  checks[[definition]] <- compare_intervals(rebuilt,lab,paste("150 bp",definition))
}
methods <- read64("consensus_rebuild.tsv",audit64)
levels <- read64("extent_levels.tsv",out)
exact <- read64("exact_matches.tsv",out)
epi <- read64("epi_widths.tsv",out)
files <- read64("epi_files.tsv",out)
d <- subset(epi,!canonical & width==150)
current <- data.frame(n=c(levels$n,exact$subtract_one[5],d$n,files$rows,d$matched),
           n_autosome=c(levels$autosomes,rep(NA_integer_,10)),n_lt150=c(levels$short,rep(NA_integer_,4),files$short,rep(NA_integer_,3)),
           n_rebuilt=c(rep(NA_integer_,10),d$n),n_lab=c(rep(NA_integer_,10),d$lab))
checks$methods <- compare_sheet(current,methods[-1L],"original Methods reconstruction",atol=0,rtol=0)
rules <- read64("consensus_rules.tsv",audit64)
r <- exact[c(1:4,5),]
d <- subset(epi,canonical & width==200)[c(2,1,3),]
measurements <- data.frame(n_rule=c(r$intervals,d$n),identical=c(r$as_written,d$matched),
              table_rows=c(rep(nrow(read64("reported_keys.tsv.gz",out)),5L),d$lab))
checks$rules <- compare_sheet(measurements,rules[c(1:4,8,5:7),3:5],"candidate table identities",atol=0,rtol=0)
legacy <- subset(epi,!canonical & group=="without_ctrl2")
lines <- with(legacy,sprintf("rebuild >=2 of 5 files, width>=%d: %d regions; identical to lab ATAC_ctrl.bed: %d of %d",
                           width,n,matched,lab))
checks$widths <- compare_sheet(data.frame(line=lines),
   data.frame(line=grep("^rebuild",log64("v5_epi_ctrl"),value=TRUE)),"Epi five-file thresholds")
six <- subset(epi,!canonical & group=="ctrl" & width==200L)
check <- with(six,sprintf("six-file >=2, >=200 bp: %d regions; identical to lab ATAC_ctrl.bed: %d of %d",n,matched,lab))
stopifnot(check %in% log64("v9_epi_ctrl_six"),six$lab==six$contained)
match <- read64("agreement.tsv",out)
line <- with(match,sprintf("start offset -%d: %s.bed: %d rows; table regions reproduced exactly %d / %d",
                         subtracted,file,rows,identical,tested))
checks$lab <- compare_sheet(data.frame(line),data.frame(line=grep("^start offset",log64("v19_consensus_match"),value=TRUE)),
                            "two start conventions and five laboratory files")
x <- read64("merged_intervals.tsv.gz",out)
checks$union <- compare_intervals(x,read_trial("union.bed.gz"),"all lab consensus BED rows")
for (name in c("ctrl","mut")) {
  suffix <- if (name=="ctrl") "control" else "mutant"
  path <- paste0("/data2/rs_256/hic/cool/mariner_hi-c/peaks/atac_seq/consensus_",suffix,"_all.bed")
  checks[[paste0("lab_",name)]] <- compare_intervals(read_bed(path),read_trial(paste0(name,".bed.gz")),
                                      paste("recovered per-genotype consensus",name))
}
dropped <- read64("omitted.tsv.gz",out)
y <- read_trial("dropped.txt.gz","key")
x <- with(dropped,paste0(chr,":",start,"-",end))
checks$omitted <- compare_sheet(data.frame(key=x),y,"every omitted region",key="key")
stopifnot(sum(dropped$blacklisted)==0L)
summary <- sprintf("n %d min %d median %d max %d",length(x),min(dropped$width),median(dropped$width),max(dropped$width))
stopifnot(summary %in% log64("v20_consensus_rule"))
p <- read64("placements.tsv",out)
display <- with(p[1,],sprintf("A. summit-run midpoints inside union-extent >=2-file regions: %d / %d; union regions: %d; with 0 windows %d, 1 window %d, >1 windows %d",
                      assigned,windows,regions,absent,one,multiple))
old <- grep("^A[.]",readLines(file.path(study64,"logs/final_checks.log")),value=TRUE)
checks$placement <- compare_sheet(data.frame(line=display),data.frame(line=old),"legacy midpoint test")
# Independent sorted-start lookup for the original and corrected positions.
eligible <- subset(extent,files>=2L)
pos <- read64("summit_positions.tsv.gz",out)
for (rule in c("fixed_bed","first_center","midpoint")) {
  hits <- rep(NA_integer_,nrow(pos))
  for (chr in unique(pos$chr)) {
    rows <- which(pos$chr==chr)
    j <- which(eligible$chr==chr)
    if (!length(j)) next
    points <- pos[[rule]][rows]
    k <- findInterval(points,eligible$start[j])
    ok <- which(k>0)
    use <- ok[points[ok]<eligible$end[j[k[ok]]]]
    hits[rows[use]] <- j[k[use]]
  }
  checks[[rule]] <- compare_sheet(data.frame(id=pos[[paste0(rule,"_region")]]),data.frame(id=hits),
                                  paste("per-window",rule),atol=0,rtol=0)
}
write_checks(do.call(rbind,checks),"verification/rna/64_consensus.tsv")
