# 65_histones/02_crossmark/section_65i_laboratory_tables.R
# Do active and repressed control sites gain the opposite mark?
# Unit    One tested row of a laboratory table, linked to the full
#         single-control BED by chromosome, unshifted start and end.
# Inputs  Six laboratory DiffBind exports, 65h control regions.
# Outputs 65_histones/02_crossmark/tables/{panels,lab_summary,
#         lab_directions,lab_colocation}.tsv and lab_rows.tsv.gz,
#         candidate_rows.tsv.gz, unmatched_reports.tsv.
# From research/R in mariner_env run
# Rscript 65_histones/02_crossmark/section_65i_laboratory_tables.R

source("shared/precision.R")
source("65_histones/01_runs/report_reader.R")
folder <- "/data2/rs_256/workdir/DPA"
out <- "65_histones/02_crossmark/tables"
beds <- read.delim(file.path(out,"regions.tsv.gz"))
panels <- data.frame(
  analysis=c("K27me3_inK27ac","K27ac_inK27me3","ATAC_inK27ac","ATAC_inK27me3",
             "K27ac_inK27ac","K27me3_inK27me3"),
  claim=c("4C/S7B","4H/S7D","S6G","S6I","control (2A/2B-like)","control (3A-like)"),
  mark=c("H3K27me3","H3K27ac","ATAC","ATAC","H3K27ac","H3K27me3"),
  peakset=rep(c("inK27ac","inK27me3"),3))
stem <- paste0(panels$analysis,"_Bap1",ifelse(panels$mark=="ATAC","","_adult"))
panels$file <- file.path(folder,sub("^in","in_",panels$peakset),stem,
                         paste0(stem,"_diffbind_results.txt"))
write_precise(panels,file.path(out,"panels.tsv"))

# 1. The fitted Fold and the difference in reported group concentrations
# measure distinct quantities. Inspect 4C before looking across panels.
read_panel <- function(panel) {
  x <- read_report(panel$file)
  stopifnot(identical(x$concentration,c("Conc_mut","Conc_ctrl")))
  d <- x$data
  d$peak_id <- d$coordinate
  d$analysis <- panel$analysis
  d$Conc_mut <- d$A
  d$Conc_ctrl <- d$B
  d$dConc <- d$Conc_mut-d$Conc_ctrl
  d$disagree <- sign(d$Fold)!=sign(d$dConc)
  d$auto <- d$chr %in% paste0("chr",1:19)
  b <- beds[beds$set==panel$peakset,]
  d$candidate <- match(d$peak_id,b$peak_id)
  d$plus_one <- d$peak_id %in% interval_id(b$chrom,b$start+1L,b$end)
  if (anyDuplicated(d$peak_id)) {print(head(d[duplicated(d$peak_id),])); stop(panel$analysis)}
  d[setdiff(names(d),c("A","B","coordinate"))]
}
four_c <- read_panel(panels[1,])
print(head(four_c[c("peak_id","Fold","Conc_mut","Conc_ctrl","dConc","FDR","candidate")]))
reports <- c(list(four_c),lapply(2:nrow(panels),function(i) read_panel(panels[i,])))
names(reports) <- panels$analysis
tested <- do.call(rbind,reports)
unmatched <- subset(tested,is.na(candidate))
write_precise(unmatched,file.path(out,"unmatched_reports.tsv"))
if (nrow(unmatched)) {print(head(unmatched)); stop("Rows outside the nominated BED")}
write_precise(tested,file.path(out,"lab_rows.tsv.gz"))

# 2. Work from the original BED towards each test. This also preserves
# excluded peaks that cannot be found by starting at the report.
candidate_rows <- function(panel) {
  b <- beds[beds$set==panel$peakset,]
  d <- reports[[panel$analysis]]
  b$analysis <- panel$analysis
  b$report_row <- d$row[match(b$peak_id,d$peak_id)]
  b$kept <- !is.na(b$report_row)
  b$width_bed <- b$end-b$start
  b
}
candidates <- do.call(rbind,lapply(seq_len(nrow(panels)),function(i) candidate_rows(panels[i,])))
write_precise(candidates,file.path(out,"candidate_rows.tsv.gz"))
dropped <- subset(candidates,!kept & !blacklisted & canonical)
print(with(dropped,table(analysis,autosomal)))
print(aggregate(width_bed~analysis,dropped,function(x) c(min=min(x),median=median(x),max=max(x))))

# 3. Significant increases and decreases need their own denominator.
# Compare the direction in all rows and the strictly significant tails.
summary_panel <- function(d) {
  data.frame(table=d$analysis[1],rows=nrow(d),up_FDR05=sum(d$up),down_FDR05=sum(d$down),
    up_over_down=sum(d$up)/max(1,sum(d$down)),fold_sign_agrees_conc=sum(!d$disagree),
    exact_bed_match_start_plus1=sum(d$plus_one),exact_bed_match_start0=sum(!is.na(d$candidate)),
    width_eq_end_minus_start_plus1=sum(d$width==d$end-d$start+1L),
    n_chrom=length(unique(d$chr)),has_chrX="chrX" %in% d$chr,
    median_width=median(d$width),max_width=max(d$width),min_width=min(d$width),
    frac_up_all=mean(d$Fold>0),median_fold=median(d$Fold))
}
direction <- function(d,scope) {
  if (scope=="auto") d <- d[d$auto,]
  sig <- d$FDR<=.05
  data.frame(table=d$analysis[1],scope,n=nrow(d),up=sum(sig & d$Fold>0),down=sum(sig & d$Fold<0),
      up_lt=sum(d$up),down_lt=sum(d$down),frac_fold_pos=mean(d$Fold>0),median_fold=median(d$Fold),
      frac_dconc_pos=mean(d$dConc>0),median_dconc=median(d$dConc),
      sig_sign_disagree=sum(sig & d$disagree),median_fold_minus_dconc=median(d$Fold-d$dConc))
}
summary_all <- do.call(rbind,lapply(reports,summary_panel))
directions <- do.call(rbind,lapply(reports,function(d) rbind(direction(d,"all"),direction(d,"auto"))))
print(directions[c("table","scope","n","up","down","frac_fold_pos","median_dconc","sig_sign_disagree")])
write_precise(summary_all,file.path(out,"lab_summary.tsv"))
write_precise(directions,file.path(out,"lab_directions.tsv"))

# 4. The co-location question arose after the marginal counts were
# known. Pair sites by coordinate. An absent test is not a non-call.
ac <- reports$K27ac_inK27ac
ac$ac_class <- ifelse(ac$FDR<=.05,ifelse(ac$Fold<0,"ac_down","ac_up"),"ac_unch")
shared <- function(name) {
  o <- reports[[name]]
  z <- merge(ac[c("peak_id","ac_class","auto")],o[c("peak_id","Fold","FDR")],by="peak_id",all=TRUE)
  z$other <- name
  z$both <- !is.na(z$ac_class) & !is.na(z$Fold)
  z
}
mates <- rbind(shared("K27me3_inK27ac"),shared("ATAC_inK27ac"))
print(with(mates,table(other,both)))
write_precise(mates,file.path(out,"lab_peak_pairs.tsv.gz"))
fraction <- function(d,scope,direction) {
  use <- d$both & (scope=="all" | d$auto)
  x <- d[use,]
  x$hit <- x$FDR<=.05 & if (direction=="up") x$Fold>0 else x$Fold<0
  y <- aggregate(cbind(hits=as.integer(hit),n=rep(1L,nrow(x)))~other+ac_class,x,sum)
  data.frame(y,direction,scope,pct=100*y$hits/y$n)
}
co <- rbind(fraction(mates,"all","up"),fraction(mates,"all","down"),
            fraction(mates,"auto","up"),fraction(mates,"auto","down"))
print(subset(co,scope=="auto" & other=="K27me3_inK27ac" & direction=="up"))
write_precise(co,file.path(out,"lab_colocation.tsv"))
cat("Saved",nrow(tested),"tested rows and",nrow(candidates),"candidate links in",out,"\n")
