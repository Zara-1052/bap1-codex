# 65_histones/04_overlap/history/section_65s3_march_export.R
# Does the optional March table describe the comparisons drawn in the circles?
# Unit    One row feature and one permuted column feature in the 8 x 8 plot.
# Inputs  65s2 recovered values and the March 260304 laboratory QMD.
# Outputs 65_histones/04_overlap/history/{march_matrix,march_optional,
#         march_named,march_changes,march_ranks}.tsv and march_circles.pdf.
# From research/R in cleave run
# Rscript 65_histones/04_overlap/history/section_65s3_march_export.R

suppressPackageStartupMessages(library(ggplot2))
source("shared/precision.R")
folder <- "65_histones/04_overlap"
out <- file.path(folder,"history")
code <- "/data2/rs_256/workdir/overlap/runs/260304_randomizeregions/assoc_analysis_randomizeregions.qmd"
records <- subset(read.delim(file.path(folder,"tables/earlier_stats.tsv")),archive=="March")
features <- c("ATAC","K27ac","K119ub","K27me3")
data.table::setDTthreads(1L)

# 1. The retained QMD assigns row_features twice. The only direct
# assignment to col_features is commented out. Both axes of the
# surviving full-peak figure give this same order explicitly.
lines <- trimws(readLines(code,warn=FALSE))
print(grep("^(#?col_features|row_features) *<-",lines,value=TRUE))
row_features <- paste(rep(features,each=2),"fullpeak",rep(c("up","down"),4),sep="_")
col_features <- row_features
grid <- expand.grid(column=col_features,row=row_features,stringsAsFactors=FALSE)
grid$position <- match(grid$row,row_features)

# 2. The matrix code looks up each row by name. The old object
# indexes the permuted set by column. Its ordering is consequential
# for the null mean even though observed pair counts are symmetric.
named <- match(paste(grid$column,grid$row),paste(records$source,records$target))
stopifnot(!anyNA(named))
display <- data.frame(grid,records[named,c("overlaps","mean","padj","log2_oe","negative_log10_q")])
display$scaled <- display$log2_oe*pmin(10,display$negative_log10_q)
display$clipped_oe <- pmax(-3,pmin(3,display$log2_oe))
display$clipped_scaled <- pmax(-2,pmin(2,display$scaled))
display$text <- sprintf("%.2f",display$log2_oe)
write_precise(display,file.path(out,"march_matrix.tsv"))

# 3. The optional final block uses numeric row i, regardless of
# name. It also adds one to both counts, unlike the figure. Retain
# the pseudocount to isolate the row mismatch. The export itself
# was not retained, so the two tables below are conditional replays.
optional <- function(index) {
  source <- records[index,]
  value <- log2((source$overlaps+1)/(source$mean+1))
  data.frame(grid,actual_row=source$target,observed=source$overlaps,expected=source$mean,
       log2_oe=value,q=source$padj,negative_log10_q=-log10(source$padj+1e-300),
       direction=ifelse(value>0,"Enriched","Depleted"),significant=source$padj<.05)
}
position <- vapply(seq_len(nrow(grid)),function(i)
       which(records$source==grid$column[i])[grid$position[i]],integer(1))
old <- optional(position)
updated <- optional(named)
changed <- data.frame(grid,mislabelled=old$actual_row!=grid$row,
    changed_count=old$observed!=updated$observed,changed_sign=old$direction!=updated$direction,
    changed_call=old$significant!=updated$significant,
    changed_by_pseudocount=sign(updated$log2_oe)!=sign(display$log2_oe))
print(colSums(changed[4:8]))
write_precise(old,file.path(out,"march_optional.tsv"))
write_precise(updated,file.path(out,"march_named.tsv"))
write_precise(changed,file.path(out,"march_changes.tsv"))
leaders <- function(x,label) {
  high <- head(order(-round(x$log2_oe,3)),10L)
  low <- head(order(round(x$log2_oe,3)),10L)
  data.frame(version=label,tail=rep(c("high","low"),each=10),rank=1:10,x[c(high,low),])
}
write_precise(rbind(leaders(old,"numeric"),leaders(updated,"named")),file.path(out,"march_ranks.tsv"))

# 4. The figure has no +1 correction. Use a finite floor for
# zero overlap and show the randomized column labels explicitly.
display$column <- factor(gsub("_fullpeak_"," ",display$column),gsub("_fullpeak_"," ",col_features))
display$row <- factor(gsub("_fullpeak_"," ",display$row),rev(gsub("_fullpeak_"," ",row_features)))
plot <- ggplot(display,aes(column,row))+
  geom_point(aes(size=abs(log2_oe),fill=log2_oe),shape=21,stroke=0)+
  geom_text(aes(label=text,colour=log2_oe<=-6),size=3.4)+
  scale_fill_gradient2(low="#404040",mid="white",high="#009D9D",midpoint=0,name="log₂ O/E")+
  scale_size_area(max_size=19,guide="none")+
  scale_colour_manual(values=c("FALSE"="#132E3E","TRUE"="white"),guide="none")+
  coord_fixed()+labs(title="March full-peak comparison",subtitle="Observed pairs relative to the archived genome-wide expectation",
       x="Permuted set",y="Fixed target",caption="Historical candidate. Circle area tracks magnitude. Zero overlap is shown at −10.")+
  theme_minimal(base_size=11)+theme(axis.text.x=element_text(angle=40,hjust=1),
      plot.title=element_text(face="bold"),plot.caption=element_text(hjust=0),
      plot.margin=margin(14,18,12,14))
ggsave(file.path(out,"march_circles.pdf"),plot,width=8.9,height=7.6,bg="white",device=cairo_pdf)
cat("Saved all 64 named cells, optional export and corrected row assignments in",out,"\n")
