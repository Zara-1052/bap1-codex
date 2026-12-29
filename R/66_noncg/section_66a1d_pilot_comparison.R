# 66_noncg/section_66a1d_pilot_comparison.R
# Do the pilot QC summaries use comparable denominators for both methods?
# Unit  an adult male mouse assayed once by WGBS and once by EM-seq
# Inputs  66a1b and 66a1c per-library quality records and cytosine totals
# Outputs  66_noncg/tables/pilot_quality/{comparison,displayed,earlier,
#          readout_changes,mouse_differences,context_differences}.tsv
#          and 66_noncg/figures/pilot_quality.pdf
# Working directory  research/R
# Rscript 66_noncg/section_66a1d_pilot_comparison.R

suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables/pilot_quality"
figure <- "66_noncg/figures/pilot_quality.pdf"
wg <- fread(file.path(out,"wgbs_reads.tsv"))
em <- fread(file.path(out,"em_reads.tsv"))
sizes <- fread(file.path(out,"wgbs_insert_sizes.tsv"))
methyl <- rbind(fread(file.path(out,"wgbs_contexts.tsv")),fread(file.path(out,"em_contexts.tsv")))
autosomal <- fread("66_noncg/tables/pilot_mbias.tsv")[chrom_group=="autosomes" & trim_either_end==0L]
ids <- c("sample","method")
platforms <- c("WGBS","EM-seq")

# 66a1d.1  Put read pairs, coverage and cytosine observations side by side
# For WGBS the mapping denominator is trimmed pairs. For EM it is primary
# reads passing QC. Compare usable pairs per raw pair as a common metric.
# For Q30 the WGBS unit is a read and the EM unit is a base.
stopifnot(setequal(wg$sample,em$sample),!anyDuplicated(wg$sample),!anyDuplicated(em$sample))
fields <- c("raw_reads","q20_pct","q30_pct","mapping_pct","duplication_pct","coverage","unique_pairs","retained_pct","full_bp")
wg[,full_bp:=sizes$full_bp[match(sample,sizes$sample)]]
combined <- rbind(wg[,c(ids,fields),with=FALSE],em[,c(ids,fields),with=FALSE])
combined[, genotype:=sub("_.*","",sample)]
combined[, quality_unit:=ifelse(method=="WGBS","read","base")]
combined[, depth_source:=ifelse(method=="WGBS","mapped bases","assumed read length")]
context <- dcast(methyl,sample+method~context,value.var="pct")
comparison <- merge(combined,context,by=ids)
stopifnot(nrow(comparison)==8L,!anyNA(comparison))
print(comparison[,.(sample,method,unique_pairs,retained_pct,coverage,CpG,CHG,CHH,CH)])
write_precise(comparison,file.path(out,"comparison.tsv"))

# 66a1d.2  Reconstruct two historical display choices ----------------------
# First preserve full precision until the final displayed decimal. A
# second calculation tests whether a prior two-decimal display of Q30
# could give a different result. The archived worksheet is not available.
rounded <- function(x,digits) floor(x*10^digits+.5)/10^digits
shown <- comparison[,.(sample,method,genotype,raw_reads,unique_pairs,
    q20_pct=rounded(q20_pct,1),q30_pct=rounded(q30_pct,1),
    mapping_pct=rounded(mapping_pct,ifelse(method=="WGBS",1,2)),
    duplication_pct=rounded(duplication_pct,1),coverage=rounded(coverage,2),
    retained_pct=rounded(retained_pct,1),insert_bp=full_bp,CpG=rounded(CpG,1),
    CHG=rounded(CHG,ifelse(method=="WGBS",1,2)),CHH=rounded(CHH,ifelse(method=="WGBS",1,2)),
    CH=rounded(CH,2))]
earlier <- copy(shown)
earlier[method=="WGBS",q30_pct:=rounded(rounded(wg$q30_pct[match(sample,wg$sample)],2),1)]
earlier[method=="WGBS",insert_bp:=sizes$histogram_bp[match(sample,sizes$sample)]]
change <- merge(earlier,shown,by=ids,suffixes=c("_earlier","_direct"))
changed <- change[q30_pct_direct!=q30_pct_earlier | insert_bp_direct!=insert_bp_earlier,
                 .(sample,method,q30_pct_earlier,q30_pct_direct,insert_bp_earlier,insert_bp_direct)]
print(changed)
fwrite(earlier,file.path(out,"earlier.tsv"),sep="\t")
fwrite(shown,file.path(out,"displayed.tsv"),sep="\t")
fwrite(changed,file.path(out,"readout_changes.tsv"),sep="\t")

# 66a1d.3  Check what the changed insert summary can affect ----------------
# Keep all animals in the comparison. No selection or model here uses a
# threshold on Q30 or insert size. Use the unrounded context percentages
# for biological differences. Differences are EM minus WGBS for one mouse.
index <- match(em$sample,wg$sample)
paired <- data.table(sample=em$sample,
    paired_yield_points=em$retained_pct-wg$retained_pct[index],
    insert_gap_histogram_bp=em$full_bp-sizes$histogram_bp[match(em$sample,sizes$sample)],
    insert_gap_bp=em$full_bp-wg$full_bp[index])
print(paired)
write_precise(paired,file.path(out,"mouse_differences.tsv"))
ch <- dcast(methyl,sample+context~method,value.var="pct")
setnames(ch,"EM-seq","EM")
ch[, change:=EM-WGBS]
a <- autosomal[,.(autosome_EM=100*sum(meth)/sum(n)),by=.(sample=sample_id,context)]
pooled <- autosomal[context!="CpG",.(context="CH",autosome_EM=100*sum(meth)/sum(n)),by=.(sample=sample_id)]
context_effects <- merge(ch,rbind(a,pooled),by=c("sample","context"))
context_effects[, adding_X_Y:=EM-autosome_EM]
print(context_effects[context=="CH"])
write_precise(context_effects,file.path(out,"context_differences.tsv"))

# 66a1d.4  Keep each mouse visible and separate yield from modification ----
# The low WGBS depth of mouse 3201 affects which positions can be paired.
# The right panel pools CHG and CHH counts. It provides no independent
# estimate of conversion error in a tissue that can contain genuine mCH.
comparison[,mouse:=sub(".*_","",sample)]
comparison[,method:=factor(method,levels=platforms)]
write_precise(comparison,file.path(out,"plot_values.tsv"))
style <- theme_minimal(base_size=11) + theme(panel.grid.minor=element_blank(),
    panel.grid.major.y=element_blank(),plot.title=element_text(size=12,face="bold",colour="#132F46"),
    plot.subtitle=element_text(size=10,margin=margin(b=10)),legend.position="bottom",legend.title=element_blank())
panel <- function(field,title,description,label) {
    ggplot(comparison,aes(.data[[field]],mouse,group=mouse)) +
        geom_line(colour="#8FA6AF",linewidth=.6,orientation="y") +
        geom_point(aes(colour=method,shape=method),size=3.1) +
        scale_colour_manual(values=c(WGBS="#AC531F","EM-seq"="#096A79")) +
        scale_shape_manual(values=c(WGBS=16,"EM-seq"=15)) +
        scale_y_discrete(limits=rev(c("3139","3200","3201","3391"))) +
        labs(title=title,subtitle=description,x=label,y="Pilot mouse") + style
}
yield_plot <- panel("retained_pct","A    How many read pairs remain?",
    "After alignment and duplicate removal","Retained pairs / raw pairs (%)")
ch_plot <- panel("CH","B    What is the observed CH rate?",
    "Modified calls among CHG and CHH calls","Modified CH (%)")
page <- (yield_plot | ch_plot) + plot_layout(guides="collect") +
    plot_annotation(title="Two assays on the same four pilot mice",
      caption=paste0("Each line links two libraries from one mouse. 3139 and 3200 are controls. 3201 and 3391 are mutants.\n",
                     "WGBS used read-end exclusions. EM-seq includes all read positions on autosomes, X and Y."),
      theme=theme(plot.title=element_text(face="bold",colour="#132F46"),
        plot.caption=element_text(hjust=0,size=9.3,lineheight=1.35),
        plot.background=element_rect(fill="white",colour=NA),plot.margin=margin(14,17,14,17))) &
    theme(legend.position="bottom")
ggsave(figure,page,width=10,height=5.2,device=grDevices::cairo_pdf)
cat("Saved",figure,"and the reported and corrected summaries in",out,"\n")
