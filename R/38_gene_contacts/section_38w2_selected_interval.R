# 38_gene_contacts/section_38w2_selected_interval.R
# Which pools and intervals account for a single gene's displayed response?
# Unit  one measured 5 kb interval in one coding gene, and the eight DNA pools at one age
# Inputs  38w1 ordered positions and gene summary index
# Outputs  examples/viewer/<gene>_<age>_<measure>/ with a 77-column export,
#          bins.tsv, pools.tsv, summary.tsv, axes.tsv and profile.pdf
# Working directory  research/R
# Rscript 38_gene_contacts/section_38w2_selected_interval.R

suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
source("shared/precision.R")
source("38_gene_contacts/viewer_measurements.R")
setDTthreads(1L)
folder <- "38_gene_contacts/tables/viewer"
positions <- readRDS(file.path(folder,"positions.rds"))
genes <- fread(file.path(folder,"gene_index.tsv.gz"))
symbol_or_id <- "Ank3"
age <- "P12"
mark <- "F"
selected <- 3L                  # Use NA_integer_ for the highest P20 bin.
labels <- c(M="5mCG",H="5hmCG",T="Total modified CG",F="5hmCG share")

# 38w2.1  Look up the gene before choosing the visible measurement ---------
# The same 77 fields are exported at either age. For an ambiguous symbol
# or a gene absent from this population, inspect the possible matches
# and the omitted-gene list prepared during 38w1.
query <- tolower(trimws(symbol_or_id))
matches <- genes[grepl(query,tolower(symbol),fixed=TRUE) | grepl(query,tolower(gene_id),fixed=TRUE)]
item <- matches[tolower(symbol)==query | tolower(gene_id)==query | sub("[.].*$","",tolower(gene_id))==query]
if (nrow(item)!=1L) {
    print(head(matches))
    print(fread(file.path(folder,"omitted_genes.tsv.gz"))[tolower(name)==query])
    stop("Select a single eligible symbol or gene ID.")
}
stopifnot(age %in% c("P12","adult"),mark %in% names(labels))
out <- file.path("38_gene_contacts/examples/viewer",paste(item$symbol,age,mark,sep="_"))
dir.create(out,showWarnings=FALSE,recursive=TRUE)
idx <- item$row + seq_len(item$bins)
export <- profile_export(positions,idx)
stopifnot(ncol(export)==77L,all(export$gene_id==item$gene_id),nrow(export)==item$bins)
if (is.na(selected)) selected <- which.max(export$P20_signal)
stopifnot(selected>=1L,selected<=nrow(export))
print(item[,.(gene_id,symbol,chrom,start,end,strand,bins,fifth,n_per_tail)])
print(export[selected,1:13])
write_precise(export,file.path(out,paste0(item$symbol,"_5kb.tsv")))

# 38w2.2  Inspect exactly the pools represented by the selected point ------
# F is 100 times H/(M+H) in the bin and pool. Use the acquisition labels
# to pick all eight values for this age. A P12 suffix labels replicate
# pools within sex and has no matched-batch interpretation.
libraries <- positions$libraries
samples <- libraries[libraries$stage==age]
columns <- paste(mark,samples$sample_id,sep="_pct_")
z <- as.matrix(export[, ..columns])
stopifnot(identical(samples$condition,rep(c("control","mutant"),each=4L)))
pairs <- data.table(sex=samples$sex[1:4],control_id=samples$sample_id[1:4],mutant_id=samples$sample_id[5:8],
    control=z[selected,1:4],mutant=z[selected,5:8])
pairs[, change:=mutant-control]
print(pairs)
write_precise(pairs,file.path(out,"pools.tsv"))

# 38w2.3  Average sampled bins first. Missing intervals remain gaps --------
# The difference of means equals the mean of contrasts. The two extremes
# leave the middle positions out of the displayed high-minus-low gap.
bins <- cbind(export[,1:13],group_means(z))
bins[, midpoint := start+2500L]
bins[, selected_bin := seq_len(.N)==selected]
group <- list(all=seq_len(nrow(bins)),high=which(bins$within_group=="High"),low=which(bins$within_group=="Low"))
means <- do.call(rbind,lapply(group,function(rows) colMeans(z[rows,,drop=FALSE])))
summary <- cbind(data.table(region=names(group)),group_means(means))
results <- c("control","mutant","change")
gap <- summary[region=="high", ..results]-summary[region=="low", ..results]
summary <- rbind(summary,cbind(data.table(region="gap"),gap))
print(summary)
stopifnot(abs(summary[region=="gap",change]-item[[paste(age,mark,"gap",sep="_")]])<1e-8,
          abs(mean(pairs$change)-bins$change[selected])<1e-10)
limits <- profile_limits(bins)
write_precise(summary,file.path(out,"summary.tsv"))
write_precise(bins,file.path(out,"bins.tsv"))
write_precise(limits,file.path(out,"axes.tsv"))

# 38w2.4  Follow the measured regions along the annotated span -------------
# Interval widths and the pale band are drawn in base pairs. The frequency
# axis and the signed difference axis rescale to this gene and measure.
location <- bins$start[selected]
highlight <- annotate("rect",xmin=location,xmax=location+5000,ymin=-Inf,ymax=Inf,
                      fill="#F5BC48",alpha=.4)
x <- scale_x_continuous(limits=c(item$start,item$end),expand=expansion(0),
                        labels=function(v)format(v,big.mark=",",scientific=FALSE,trim=TRUE))
style <- theme_minimal(base_size=11) + theme(panel.grid.minor=element_blank(),
    panel.grid.major.x=element_blank(),legend.position="bottom",legend.title=element_blank(),
    plot.title=element_text(colour="#132F46",face="bold",size=11),
    axis.title.x=element_blank(),axis.text.x=element_blank())
activity <- ggplot(bins,aes(midpoint,P20_signal)) + highlight +
    geom_col(aes(fill=within_group),width=4500) +
    scale_fill_manual(values=c(High="#00765E",Low="#637786",Middle="#C0D1D7")) +
    scale_y_continuous(limits=c(0,limits$acetylation)) +
    labs(title="Normal P20 H3K27ac",y="Signal") + x + style
levels <- ggplot(bins,aes(midpoint,control)) + highlight +
    geom_segment(aes(xend=midpoint,yend=mutant),colour="#8095A6") +
    geom_point(aes(colour="Control"),size=1.8) +
    geom_point(aes(y=mutant,colour="Mutant"),shape=18,size=2.2) +
    scale_colour_manual(values=c(Control="#155C95",Mutant="#893466")) +
    scale_y_continuous(limits=c(0,limits$percent)) +
    labs(title=paste(age,labels[[mark]]),y="Percent") + x + style
change <- ggplot(bins,aes(midpoint,change)) + highlight +
    geom_hline(yintercept=0,colour="#7892A1") + geom_col(width=4500,fill="#39556B") +
    scale_y_continuous(limits=c(-limits$change,limits$change)) +
    labs(title="Mutant minus control",y="Points",x=paste(item$chrom,"position (mm10, bp)")) +
    x + style + theme(axis.text.x=element_text(size=9),axis.title.x=element_text())
page <- activity / levels / change + plot_annotation(
    title=paste(item$symbol,"·",age,"·",labels[[mark]]),
    subtitle=sprintf("%s. Higher minus lower acetylation difference in change, %+.3f points.",
                     item$gene_id,summary[region=="gap",change]),
    caption=sprintf("Yellow marks measured interval %d at %s [%s, %s). Example chosen after analysis.",
                    selected,item$chrom,format(location,big.mark=","),format(location+5000,big.mark=",")),
    theme=theme(plot.title=element_text(face="bold",size=17,colour="#132F46"),
        plot.caption=element_text(hjust=0),plot.margin=margin(15,18,15,18),
        plot.background=element_rect(fill="white",colour=NA)))
ggsave(file.path(out,"profile.pdf"),page,width=10.5,height=7.3,device=grDevices::cairo_pdf)
cat("Saved all position values for",item$symbol,"and the selected profile in",out,"\n")
