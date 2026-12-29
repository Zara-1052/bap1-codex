source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
reference <- "../reviews/opus_audit/chromhmm/results"
out <- "29_chromhmm/tables"
verify <- file.path(dirname(reference),"verify/results")
source("shared/intervals.R")
check_printed <- function(label,fields,destination,keys) {
  x <- new(destination)
  y <- old(basename(destination))
  compare_printed(paste0("29ch_",label),x,y,keys,"%.5g",quantities=fields)
}
check_printed("tss",c("share_state_bins_within_1kb","genome_share_within_1kb","fold","share_segments_within_1kb"),
    "promoters/tss_location.tsv",c("tss_set","state"))
check_printed("spacing",c("share_with_neighbour_within_5kb","median_segment_bp","share_segments_200_to_600bp"),
    "promoters/segment_spacing.tsv","state")
check_printed("hic","share","models/hic_model_correspondence.tsv",c("model","state_251230","hic_state"))
check <- new("promoters/promoter_sensitivity.tsv")
tss <- readLines(file.path(verify,"tss_check.txt"))
original <- fread(text=tss[6:48],sep="\t")
fields <- names(original)
compare_printed("29ch09_tss",check[,..fields],original,c("state","unit","set","flank_bp"),"%.4f",quantities="frac")
stopifnot(check[state=="S3" & unit=="seg" & set=="tss_tx_pc" & flank_bp==1000,within]==3314897L,
          check[state=="S14" & unit=="seg" & set=="tss_tx_pc" & flank_bp==1000,within]==13958945L)
support <- new("promoters/k4_support.tsv")
stopifnot(support[id=="S3",n_hit]==695L,support[id=="S14",n_hit]==11639L,
       round(support[id=="S3",bp_fraction],4)==.1266,round(support[id=="S14",bp_fraction],4)==.6972)
me3 <- new("promoters/me3_state2.tsv")
stopifnot(nrow(me3)==15198L,sum(me3$state2)==13941L)
cat("Independent 42 TSS and island counts and three base-weighted comparisons checked\n")
# Every stored autosomal gene TSS must match 03 before extending
# to chrX and transcript definitions. Recheck each interval using
# base coverage cumulative sums on a reduced, ordered union.
all_genes <- record("03_regions/tables","all_genes.tsv.gz")
annotation <- new("promoters/gene_and_transcript_starts.tsv.gz")
autosomal <- annotation[feature=="gene" & chrom!="chrX",.(chrom,gene_id,strand,gene_type,tss=position)]
compare_tables("29ch08_gene_starts",autosomal,all_genes[,.(chrom,gene_id,strand,gene_type,tss)],
               c("chrom","gene_id"))
sets <- list(tss_gene_pc=annotation[feature=="gene" & gene_type=="protein_coding"],
   tss_tx_pc=annotation[feature=="transcript" & gene_type=="protein_coding"],
   tss_tx_all=annotation[feature=="transcript"])
stopifnot(all(vapply(sets,function(x) uniqueN(x,by=c("chrom","position")),1L)==c(21659,93547,131133)))
units <- new("promoters/per_unit.tsv.gz")
sizes <- new("chromosomes.tsv")
features <- list()
for (id in names(sets)) for (w in c(1000L,2500L)) {
  features[[paste(id,w,sep="_")]] <- sets[[id]][,.(chrom,start=pmax(0L,position-w),
         end=pmin(sizes$bp[match(chrom,sizes$chrom)],position+1L+w))]
}
island_file <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/acquisition/cpgIslandExt.txt.gz")
features$cpg <- fread(island_file,header=FALSE,select=2:4,col.names=c("chrom","start","end"))
features$k4 <- new("peaks/source_rows.tsv.gz")[peakset=="Bap1ad_ctrl_H3K4me3"]
for (key in names(features)) {
  z <- features[[key]]
  for (chr in sizes$chrom) {
    d <- z[chrom==chr][order(start,end)]
    d[,block:=cumsum(start>shift(cummax(end),fill=-1L))]
    merged <- d[,.(start=min(start),end=max(end)),by=block]
    area <- function(pos) {
       i <- findInterval(pos,merged$start)
       j <- pmax(1L,i)
       value <- cumsum(merged$end-merged$start)[j]-pmax(merged$end[j]-pos,0L)
       value[i==0L] <- 0L
       value
    }
    a <- units[chrom==chr]
    total <- area(a$end)-area(a$start)
    if (!all(total==a[[key]])) {
      print(head(a[total!=a[[key]]]))
      stop("Coverage: ",key," ",chr)
    }
  }
}
cat(nrow(units)*length(features),"base coverages checked on merged intervals\n")

# Recover the exact model and state names, then compare the
# reported top four 15-state overlaps from bedtools in both models.
spot <- readLines(file.path(verify,"hic_model_spotcheck.txt"))
starts <- grep("^## 251230",spot)
old_scores <- rbindlist(lapply(starts,function(i) {
  x <- fread(text=spot[i+1:4],header=FALSE,col.names=c("hic_state","share"))
  x[,state:=sub("^## 251230 (S[0-9]+) .*","\\1",spot[i])]
  x[,model:=if (grepl("intersect",spot[i])) "hic15_9mark_intersect" else "hic15_9mark_union"]
  x
}))
assigned <- new("models/segment_correspondence.tsv")
primary <- assigned[order(-main_bp),head(.SD,4L),by=.(model,state)]
compare_printed("29ch10_top_four",primary[,.(model,state,hic_state,share)],old_scores,
    c("model","state","hic_state"),"%.4f",quantities="share")
cat("Rounded differences if Y is included",primary[,sum(sprintf("%.4f",share)!=sprintf("%.4f",with_Y))],"\n")
# Check all three dense-model assignments directly on the segment
# records at 200 bp midpoints. No chromosome-wide label arrays used.
models <- new("models/model_sources.tsv")
by_bin <- readRDS(file.path(out,"models/assigned_state.rds"))
state_bins <- readRDS(file.path(out,"state_bins.rds"))
nbins <- sum(sizes$bins)
prefix <- c(0L,cumsum(sizes$bins))
for (i in 1:3) {
  intervals <- fread(models$segments[i],header=FALSE,col.names=c("chrom","start","end","emission"))
  for (state in names(state_bins)) {
    ids <- state_bins[[state]]-1L
    chr <- findInterval(ids,prefix)
    midpoint <- (ids-prefix[chr])*200L+100L
    expected <- integer(length(ids))
    for (k in seq_len(nrow(sizes))) {
      g <- intervals[chrom==sizes$chrom[k]]
      rows <- which(chr==k)
      selection <- findInterval(midpoint[rows],g$start)
      stopifnot(!any(selection==0L),all(midpoint[rows]<g$end[selection]))
      expected[rows] <- as.integer(sub("^E","",g$emission[selection]))
    }
    stopifnot(identical(expected,by_bin[[models$model[i]]][[state]]))
  }
}
cat("Checked",sum(lengths(by_bin[[1L]]))*3L,"dense assignments against independent segment records\n")
# The two local 9-mark model alternatives stage the reported BEDs.
# This is a provenance check, not a refit of an earlier HMM.
staged <- readRDS(file.path(out,"models/hic_training_beds.rds"))
training <- new("models/hic_inputs.tsv")
stopifnot(all(training$n_raw==training$raw_logged),all(training$n_standard==training$kept_logged))
root <- "/data2/rs_256/hic/cool/mariner_hi-c"
keys <- c("chrom","start","end")
for (i in seq_len(nrow(training))) {
  method <- training$method[i]
  mark <- training$mark[i]
  expected <- fread(file.path(root,"cluster/outputs/bap1_late",paste0("chromHMM_9mark_",method),
            "peak_beds",paste0(mark,".bed")),header=FALSE,select=1:3,col.names=keys)
  expected[,index:=.I]
  fresh <- copy(staged[[paste(method,mark)]])
  fresh[,index:=.I]
  compare_tables(paste0("29ch10_",method,"_",mark),fresh,expected,"index")
}
terms <- new("models/model_terms.tsv")
stopifnot(all(terms$position>0L))
document <- new("models/source_files.tsv")
stopifnot(document$md5[1L]=="41911074511cacaff2224562970b9131")
historical <- new("models/historical_inputs.tsv",chars="modified")
stopifnot(all(historical[!is.na(index),index%%2L==as.integer(control)]),
    historical[index==9L,pairs]==11892998L,historical[startsWith(file,"10ctrl"),pairs]==11777998L,
    historical[startsWith(file,"13ctrl"),modified]=="2023-05-22",
    historical[startsWith(file,"13Cdh1"),modified]=="2023-06-09")
cites <- new("models/panel_references.tsv")
stopifnot(cites[uses_chromhmm==TRUE & ref39==TRUE,.N]==5L,
          cites[uses_macs2==TRUE & ref39==TRUE,.N]==4L,cites[panel=="1I",ref40])
cat("All mark-stage keys, supplementary methods indicators and historical receipt counts verified\n")

