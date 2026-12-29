# 31_panels/historical/section_31q4_shuffle_heatmaps.R
# Which effects and significance labels were visible before the overlap panels were assembled?
# Unit    a single tested combination, including combinations omitted from the final dot panels
# Inputs  31c–e label tests, 31i and 31i3 overlaps and draws, 31n–o earlier estimates
# Outputs 31_panels/historical/staging/heatmaps/ plotted cells and significant rows
# Working directory research/R
# Rscript 31_panels/historical/section_31q4_shuffle_heatmaps.R
# The early plots include known universe and placement errors. Keep them
# as diagnostic reconstructions. See 31g and 31h for replacement estimates.

library(data.table)
library(ggplot2)
setDTthreads(1L)
source("shared/precision.R")
old <- "31_panels/historical"
tables <- "31_panels/tables"
out <- file.path(old,"staging/heatmaps")
dir.create(out,showWarnings=FALSE)
october <- fread(file.path(old,"october_from_counts.tsv"))
early <- fread(file.path(old,"early_shuffle.tsv"))
adult <- fread(file.path(old,"archive_labels.tsv"))
summit <- fread(file.path(old,"december_summits.tsv"))
revised <- fread(file.path(tables,"label_tests.tsv"))
placements <- fread(file.path(old,"spatial_tests.tsv"))[study=="loops"]
base <- fread(file.path(tables,"spatial_geometry.tsv"))[study=="loops"]

# 31q4.1  Identify each historical family before rounding ----
# The label test reports the log odds after adding 0.5 per cell.
# It writes four decimal places before drawing its two-decimal label.
label_cells <- function(d) {
  d[,.(QuerySet,TargetSet,n_query,observed,metric="log2 OR",effect=round(pmax(-10,pmin(10,log2OR)),4L),padj)]
}
staged <- lapply(split(october,october$group),label_cells)
staged$DEG_in_loops <- label_cells(adult[panel=="2E" & startsWith(QuerySet,"DEG")])
staged$P13_HM_in_cmpt_fullpeak <- label_cells(early)
staged$HM_in_TAD_cmpt_fullpeak <- label_cells(adult[panel=="1C" & !startsWith(QuerySet,"TAD_")])
staged$HM_in_TAD_cmpt_summit <- label_cells(summit)
staged$TAD_in_cmpt <- label_cells(adult[panel=="1C" & startsWith(QuerySet,"TAD_")])
staged$HM_in_loops_labelshuffle <- label_cells(revised[panel=="2E" & geometry=="annotation"])
staged$later_full_peaks <- label_cells(revised[panel=="2E" & geometry=="live"])
staged$later_RNA <- label_cells(revised[panel=="2E" & mark=="DEG"])
staged$later_anchors <- label_cells(revised[panel=="2E" & mark=="anchors"])

# 31q4.2  Spatial runs used two different color metrics ----
# The October heatmap used observed hits versus the archived placement
# mean. The November plots instead colored by covered-base log odds,
# keeping the stars from their fixed-width placement simulations.
spatial <- fread(file.path(old,"october_spatial.tsv"))
staged$Fig1_HM_in_loops <- spatial[,.(QuerySet,TargetSet,n_query=NA_integer_,observed,
                           metric="log2 O/E",effect=log2OE_perm,padj)]
joined <- merge(placements,base,by=c("study","mode","query","target"))
stopifnot(nrow(joined)==48L,all(joined$observed==joined$archived_hits))
for (kind in c("fullpeak","summit")) {
  staged[[paste0("spatial_",kind)]] <- joined[mode==kind,.(QuerySet=query,TargetSet=target,
                 n_query=n,observed,metric="base log2 OR",effect=log2OR,padj)]
}

# 31q4.3  Determine text, clipping and factor order before making a map ----
# The source colored odds or O/E with the 98th percentile of absolute
# effects as its symmetric limit. Keep the actual estimate alongside
# the color-limited estimate. Order only after computing the BH family.
cells <- rbindlist(staged,idcol="experiment")
cells[,stars:=fcase(padj<.001,"***",padj<.01,"**",padj<.05,"*",default="")]
cells[,text:=paste0(ifelse(metric=="base log2 OR",sprintf("%+.1f",effect),sprintf("%+.2f",effect)),stars)]
cells[,limit:=max(if (metric[1]=="log2 O/E") .2 else .001,quantile(abs(effect),.98)),by=experiment]
cells[,fill:=pmax(-limit,pmin(limit,effect))]
queries <- c("K27ac_up","K27ac_down","K27me3_up","K27me3_down",
             "K119ub_up","K119ub_down","ATAC_up","ATAC_down")
loop_targets <- c("loops_up","loops_down","loops_invariant")
cells[,x:=match(TargetSet,if (metric[1]=="base log2 OR") loop_targets else sort(unique(TargetSet))),by=experiment]
cells[,y:=match(QuerySet,if (metric[1]=="base log2 OR") rev(queries) else sort(unique(QuerySet))),by=experiment]
stopifnot(!anyNA(cells$x),!anyNA(cells$y),!anyDuplicated(cells,by=c("experiment","x","y")))
print(cells[,.(pairs=.N,significant=sum(padj<.05),limit=limit[1]),by=experiment])
write_precise(cells,file.path(out,"heatmap_cells.tsv"))
write_precise(cells[padj<.05],file.path(out,"significant.tsv"))

# 31q4.4  Preserve complete query and target lists for each map ----
for (run in names(staged)) {
  d <- cells[experiment==run]
  x <- d[order(x),unique(TargetSet)]
  y <- d[order(y),unique(QuerySet)]
  threshold <- d$limit[1]
  metric <- d$metric[1]
  graph <- ggplot(d,aes(x,y,fill=effect))+
     geom_tile(colour="white",linewidth=.4)+
     geom_text(aes(label=text),size=3.2)+
     scale_x_continuous(breaks=seq_along(x),labels=x,expand=expansion(add=.5))+
     scale_y_continuous(breaks=seq_along(y),labels=y,expand=expansion(add=.5))+
     scale_fill_gradient2(low="#2166ac",mid="white",high="#b2182b",midpoint=0,
              limits=c(-threshold,threshold),oob=scales::squish,name=metric)+
     labs(title=gsub("_"," ",run),subtitle="Historical display     * q < .05     ** q < .01     *** q < .001",
          x="Target",y="Query")+
     theme_minimal(base_size=11)+
     theme(panel.grid=element_blank(),axis.text.x=element_text(angle=40,hjust=1),
           plot.title=element_text(face="bold"),plot.title.position="plot")
  ggsave(file.path(out,paste0(run,".pdf")),graph,device=cairo_pdf,
         width=max(7,3.4+length(x)*1.16),height=max(4.3,2.5+length(y)*.61))
}
cat("Saved",length(staged),"maps and their labels in",out,"\n")
