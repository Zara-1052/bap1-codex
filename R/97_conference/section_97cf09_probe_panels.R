# 97_conference/section_97cf09_probe_panels.R
# How do the peak and gene counts in the four GST panels relate?
# Unit: an adult GST test, a gene with a DNA change, or an age contrast.
# Inputs: 97cf06 levels, labels, directions, overlaps and sensitivity tests.
# Outputs: figures/age_and_probe.png and the age and overlap plot tables.
# Working directory: research/R
# Rscript 97_conference/section_97cf09_probe_panels.R

suppressPackageStartupMessages({
    library(ggplot2)
    library(patchwork)
    library(dplyr)
})
source("shared/precision.R")
out <- "97_conference/figures"
dir.create(out, showWarnings=FALSE,recursive=TRUE)
read_results <- function(file) data.table::fread(file.path("97_conference/tables",file),data.table=FALSE)
peaks <- read_results("volcano_gst.tsv.gz")
bars <- read_results("overlap_bars.tsv")
aging <- read_results("age_counts.tsv")
tests <- read_results("age_enrichment.tsv")
colors <- c(gain="#B54726",loss="#2A678E",below="grey79")
base <- theme_minimal(base_size=11.5) + theme(panel.grid.minor=element_blank(),
   plot.title=element_text(size=12,face="bold"),legend.position="bottom")

# 1. Each displayed label belongs to a specific peak. A significant
# gene can intersect several such peaks including opposite calls.
label <- filter(peaks,display)
print(head(label[c("seqnames","start","end","Fold","SYMBOL")]))
# The small facet keeps six names legible. All original label assignments
# are saved with their coordinates, including overlapping names.
label$shown_here <- label$SYMBOL=="Syt1" | rank(-abs(label$Fold),ties.method="first")<=5
write_precise(label,file.path(out,"volcano_labels.tsv"))
label <- filter(label,shown_here)
calls <- ggplot(arrange(peaks,direction!="below"),aes(Fold,height)) +
    geom_point(aes(colour=direction),size=.32,alpha=.5) +
    geom_hline(yintercept=-log10(.05),linetype=2) +
    ggrepel::geom_label_repel(data=label,aes(label=SYMBOL),seed=144,size=2.55,max.overlaps=Inf,box.padding=.5, label.size=0) +
    scale_colour_manual(values=colors,name="Call") + base +
    labs(title="Adult MeCP2–GST tests", x="Mutant minus control (log₂ Fold)",y="−log₁₀ FDR")
labels <- bars %>% mutate(direction=if_else(direction=="hyper","Higher 5mCG","Lower 5mCG"),
                           probe=if_else(probe=="up","GST gain","GST loss"),
                           text=sprintf("%.1f%%",percent))
write_precise(labels,file.path(out,"probe_overlap.tsv"))
hits <- ggplot(labels,aes(direction,percent,fill=probe)) +
    geom_col(width=.63,position=position_dodge(.71)) +
    geom_text(aes(label=text),position=position_dodge(.71),vjust=-.5,size=3.2) +
    scale_y_continuous(expand=expansion(mult=c(0,.15))) +
    scale_fill_manual(values=c("GST gain"=colors[[1]],"GST loss"=colors[[2]]),name=NULL) + base +
    labs(x=NULL,y="Genes overlapping a call (%)",title="Two overlapping gene lists",
         subtitle="A gene can enter both bars. 76 genes do.")

# 2. A larger number of significant intervals in one group need not
# reflect an interaction. Spell out the second selection on the DNA list.
bars_age <- filter(aging,direction!="below")
combined <- tests %>% filter(version=="v321") %>%
   mutate(reference=recode(definition,historical="Historical target",`all DNA`="All DNA calls",
                           `both assigned`="Both groups measured"),
          reference=factor(reference,levels=c("Historical target","All DNA calls","Both groups measured"))) %>%
    select(reference,overlap_expected,overlap_observed) %>%
    tidyr::pivot_longer(starts_with("overlap"),names_to="kind",values_to="genes") %>%
    mutate(kind=if_else(kind=="overlap_observed","Observed","Expected"))
write_precise(combined,file.path(out,"age_overlap.tsv"))
write_precise(bars_age,file.path(out,"age_peaks.tsv"))
counts <- ggplot(bars_age,aes(direction,n,fill=genotype)) +
    geom_col(width=.65,position=position_dodge(.73)) +
    geom_text(aes(label=format(n,big.mark=",",trim=TRUE)),position=position_dodge(.73),vjust=-.55,size=3.3) +
    scale_fill_manual(values=c(Control="#1B7075",Mutant="#9E472F"),name=NULL) + base +
    scale_y_continuous(expand=expansion(mult=c(0,.14))) +
    labs(x="Adult relative to young",y="GST peaks",title="Age calls in each genotype")
target <- ggplot(combined,aes(reference,genes,fill=kind)) +
    geom_col(position=position_dodge(.7),width=.63) +
    geom_text(aes(label=sprintf("%.0f",genes)),position=position_dodge(.7),vjust=-.5,size=3.3) +
    scale_x_discrete(labels=c("Historical\nselection","All opposing\nDNA calls","GST assigned\non both sides")) +
    scale_y_continuous(expand=expansion(mult=c(0,.13))) + base +
    scale_fill_manual(values=c(Expected="#AEBDC8",Observed="#6B4484"),name=NULL) +
    labs(x=NULL,y="Gene symbols",title="Genes with an age gain only in mutants",
         subtitle="Overlap with higher 5mCG and lower 5hmCG")
panels <- (calls | hits) / (counts | target) +
    plot_annotation(title="Which genes entered the probe comparison?",tag_levels="A",
       caption="MeCP2–GST measures recombinant probe binding. A called age gain in mutants alone does not test an age interaction.")
ggsave(file.path(out,"age_and_probe.png"),panels,width=11.2,height=9,dpi=180)
cat("Saved age and adult probe figure with exact bar inputs in",out,"\n")
