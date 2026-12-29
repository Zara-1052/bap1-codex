# 31_panels/historical/section_31o7_july_heatmaps.R
# Which changes to the domain inputs would alter the July heatmaps?
# Unit is one query and target cell in a label-shuffle family.
# Inputs are 31o4 displayed values, 31o5 background changes and 31o6 targets.
# Outputs in 31_panels/historical/july_maps include plotted.tsv,
# display_changes.tsv, earlier.pdf and replacement.pdf.
# Working directory is research/R
# Rscript 31_panels/historical/section_31o7_july_heatmaps.R

suppressPackageStartupMessages({library(data.table);library(ggplot2)})
source("shared/precision.R")
setDTthreads(1L)
inputs <- "31_panels/historical/reconstructed"
out <- "31_panels/historical/july_maps"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
july <- fread(file.path(inputs,"july_display.tsv"),na.strings="NA")
replacement <- fread(file.path(inputs,"july_whole_domains.tsv"))
domains <- fread(file.path(inputs,"domain_backgrounds.tsv"))[version=="whole"]
domains[,group:="Fig1_TAD_in_cmpt"]
keys <- c("group","QuerySet","TargetSet")

# 1. The source prints log odds after rounding them to four decimals
# and attaches stars using the original unrounded, within-family q.
# Widening ATAC's expected-count product has no effect on either field.
# The four impossible odds are shown explicitly as invalid.
select <- function(x) x[,.(group,QuerySet,TargetSet,observed,padj,
                     odds=round(pmin(10,pmax(-10,log2OR)),4))]
before <- select(july)
after <- rbind(select(replacement),select(domains))
stopifnot(!anyDuplicated(before,by=keys),!anyDuplicated(after,by=keys))
plot_rows <- rbindlist(list(earlier=before,replacement=after),idcol="version")
plot_rows[,stars:=fcase(padj<.001,"***",padj<.01,"**",padj<.05,"*",default="")]
plot_rows[,text:=ifelse(is.finite(odds),paste0(sprintf("%+.2f",odds),stars),"invalid")]
plot_rows[,limit:=max(.001,quantile(abs(odds),.98,na.rm=TRUE)),by=.(version,group)]
plot_rows[,fill:=pmin(limit,pmax(-limit,odds))]
plot_rows[,x:=match(TargetSet,sort(unique(TargetSet))),by=.(version,group)]
plot_rows[,y:=match(QuerySet,sort(unique(QuerySet))),by=.(version,group)]
plot_rows[,page:=match(group,unique(group)),by=version]
plot_rows[,ink:=ifelse(is.finite(fill) & abs(fill)>.72*limit,"white","#172b3b")]
print(plot_rows[QuerySet=="K119ub_down" & TargetSet=="TAD_invariant"])
write_precise(plot_rows,file.path(out,"plotted.tsv"))

# 2. Record labels with changed stars and palette limits before creating
# the two books. The same q cutoffs are used for all versions. An unchanged
# numeric effect can have a different color in the modified family.
matched <- merge(plot_rows[version=="earlier"],plot_rows[version=="replacement"],
                  by=keys,suffixes=c("_earlier","_replacement"),all.y=TRUE)
matched[,star_change:=stars_earlier!=stars_replacement]
matched[,label_change:=text_earlier!=text_replacement]
print(matched[star_change==TRUE,.(QuerySet,TargetSet,text_earlier,text_replacement)])
write_precise(matched,file.path(out,"display_changes.tsv"))

# 3. Show the historical panel and the change of target on the same
# scales used by each family. Direct sign comparisons should use the
# signed numbers, since the 98th-percentile color limits are per panel.
titles <- c(Fig1_K27me3_in_cmpt_tad="H3K27me3 peaks",
            Fig1_K27ac_in_cmpt_tad="H3K27ac peaks",
            Fig1_K119ub_in_cmpt_tad="H2AK119ub peaks",
            Fig1_ATAC_in_cmpt_tad="Open chromatin",
            Fig1_DEG_in_structure="Differentially expressed genes",
            Fig1_TAD_in_cmpt="Domains in compartments",
            Fig1_loop_in_cmpt="Loop anchors in compartments",
            Fig1_loop_in_tad="Loop anchors in domains",
            Fig1_P13_K27me3_in_cmpt="P12 H3K27me3 peaks and P13 compartments",
            Fig1_P13_K27ac_in_cmpt="P12 H3K27ac peaks and P13 compartments",
            Fig1_P13_K119ub_in_cmpt="P12 H2AK119ub peaks and P13 compartments")
heatmap <- function(d,edition) {
    xlabels <- d[order(x),unique(TargetSet)]
    ylabels <- d[order(y),unique(QuerySet)]
    label <- d$group[1]
    bound <- d$limit[1]
    note <- if(edition=="replacement") "December domains with the July comparison sets" else
                "July label comparison"
    if(edition=="earlier" && any(startsWith(d$TargetSet,"TAD_")))
        note <- paste(note,"with reconstructed domains")
    if(edition=="earlier" && label=="Fig1_TAD_in_cmpt")
        note <- "Reconstructed from July counts and warnings. Four merged-background odds ratios are invalid."
    ggplot(d,aes(x,y))+
        geom_tile(aes(fill=fill),colour="white",linewidth=.8)+
        geom_text(aes(label=text,colour=ink),size=3.65,fontface="bold")+
        scale_colour_identity()+
        scale_x_continuous(breaks=seq_along(xlabels),labels=xlabels,expand=expansion(add=.5))+
        scale_y_continuous(breaks=seq_along(ylabels),labels=ylabels,expand=expansion(add=.5))+
        scale_fill_gradient2(low="#2166ac",mid="white",high="#b2182b",
             limits=c(-bound,bound),na.value="#cbd5df",name="Log₂ odds\nratio")+
        labs(title=unname(titles[label]),subtitle=note,x="Target",y="Query",
             caption="Within-family BH adjustment     * q < 0.05     ** q < 0.01     *** q < 0.001")+
        theme_minimal(base_size=12)+
        theme(panel.grid=element_blank(),plot.title=element_text(face="bold",size=18),
              plot.subtitle=element_text(colour="#32536a",margin=margin(t=4,b=15)),
              plot.title.position="plot",plot.caption.position="plot",
              plot.caption=element_text(hjust=0,colour="#36576d",margin=margin(t=14)),
              axis.text.x=element_text(angle=32,hjust=1),axis.text=element_text(colour="#20394b"),
              axis.title=element_text(colour="#36576d"),
              plot.margin=margin(20,22,17,22))
}
for(edition in c("earlier","replacement")) {
    pages <- plot_rows[version==edition]
    path <- file.path(out,paste0(edition,".pdf"))
    grDevices::cairo_pdf(path,width=13.3,height=5.7,onefile=TRUE)
    for(i in sort(unique(pages$page))) print(heatmap(pages[page==i],edition))
    grDevices::dev.off()
    cat("Saved",uniqueN(pages$page),"pages in",path,"\n")
}
