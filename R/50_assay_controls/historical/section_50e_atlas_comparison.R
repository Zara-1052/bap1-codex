# 50_assay_controls/historical/section_50e_atlas_comparison.R
# Why was a conversion artifact suspected in the adult CH measurements?
# Unit: one atlas cell, then one subclass or one adult evoC library.
# Inputs: the Liu supplementary atlas and the original adult Summary CSV.
# Outputs: 50_assay_controls/historical/atlas_*.tsv and conversion_confound.pdf.
# Working directory: research/R
# Rscript 50_assay_controls/historical/section_50e_atlas_comparison.R
# Historical comparison only. Section 50c changes which reads estimate
# background. Keep this calculation separate from the tissue estimates.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})
source("shared/precision.R")
mariner <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c")
atlas <- file.path(mariner,"biomodal/non_cg_analysis/comparison/41586_2023_6805_MOESM5_ESM.csv")
summary_file <- file.path(mariner,"biomodal/upstream/duet-1.5.0_evoC_Bap1_run_6bp/reports",
                          "evoC_Bap1_run_duet-evoC_Summary.csv")
out <- "50_assay_controls/historical"
data.table::setDTthreads(2L)
origin <- data.frame(file=c(atlas,summary_file))
origin$hash <- vapply(origin$file,function(file) digest::digest(file=file,algo="sha256"),"")
write_precise(origin,file.path(out,"atlas_sources.tsv"))

# 1. Reconstruct the complete ranking using equal weights per cell
# within subclass. Count each input record before trimming blank labels.
cells <- data.table::fread(atlas,select=c("cell","Subclass","MajorRegion","mCHFrac","mCGFrac","mCCCFrac"),
                         na.strings="",data.table=FALSE) %>% mutate(Subclass=trimws(Subclass))
stopifnot(!anyDuplicated(cells$cell))
cat(nrow(cells),"input cells.",sum(is.na(cells$Subclass) | cells$Subclass==""),"blank labels\n")
observed <- filter(cells,!is.na(Subclass),Subclass!="")
stopifnot(!anyNA(observed[c("mCHFrac","mCGFrac","mCCCFrac")]))
ranked <- observed %>% group_by(Subclass) %>%
  summarise(n=n(),mCH=100*mean(mCHFrac),mCG=100*mean(mCGFrac),mCCC=100*mean(mCCCFrac),
            in_CB=sum(MajorRegion=="CB",na.rm=TRUE),.groups="drop") %>%
  arrange(mCH) %>% mutate(rank=row_number())
print(head(ranked))
write_precise(ranked,file.path(out,"atlas_ranking.tsv"))

# 2. Reproduce the old keyword filter. An embedded 'cb ' also matches
# 'ACB '. Require CB or CBN to start a word in the corrected list.
# Show the effect of including CBX as a separate broader definition.
# No label filter is used in the full ranking or exact granule lookup.
label <- tolower(ranked$Subclass)
other <- grepl("granule|purk|cerebel|bergmann",label)
screen <- ranked %>% mutate(historical=other | grepl("cb |cbn ",label),
           exact_token=other | grepl("\\b(cb|cbn) ",label),
           include_cbx=exact_token | grepl("\\bcbx ",label))
print(filter(screen,historical | include_cbx))
print(filter(observed,Subclass %in% screen$Subclass[screen$historical!=screen$exact_token]) %>%
      count(Subclass,MajorRegion))
write_precise(screen,file.path(out,"atlas_selection.tsv"))
for (method in c("historical","exact_token","include_cbx"))
  write_precise(screen[screen[[method]],],file.path(out,paste0("atlas_",method,".tsv")))

# 3. A single specificity estimate from the pUC19 CpGs was used for
# both CHH and CHG. Its units are percent, as in the autosomal report.
raw <- read.csv(summary_file,check.names=FALSE)
libraries <- transmute(raw,sample=sample_id,condition=ifelse(grepl("ctrl",sample_id),"ctrl","mut"),
   CHH=modality_summary_chh_autosomes_modc,CHG=modality_summary_chg_autosomes_modc,
   CG=modality_summary_cg_autosomes_modc,FP=(1-dqs_puc19_modc_specificity)*100)
stopifnot(nrow(libraries)==8,all(table(libraries$condition)==4))
average <- libraries %>% group_by(condition) %>% summarise(across(c(CHH,CHG,CG,FP),mean),.groups="drop")
print(average)
write_precise(arrange(libraries,FP),file.path(out,"atlas_libraries.tsv"))
write_precise(average,file.path(out,"atlas_means.tsv"))

# 4. Estimate the fitted genotype gap from a line through all eight
# libraries. Grouping the same measurements by genotype gives the
# observed gap for comparison. Both have units of percentage points.
ctrl <- libraries$condition=="ctrl"
gap <- function(x) mean(x[!ctrl])-mean(x[ctrl])
fit_line <- function(context) {
  x <- libraries$FP
  y <- libraries[[context]]
  sxx <- sum((x-mean(x))^2)
  sxy <- sum((x-mean(x))*(y-mean(y)))
  syy <- sum((y-mean(y))^2)
  slope <- if (sxx==0 || syy==0) 0 else sxy/sxx
  r <- if (sxx==0 || syy==0) 0 else sxy/sqrt(sxx*syy)
  data.frame(context,slope,intercept=mean(y)-slope*mean(x),r,r2=r^2,n=length(x),
             dFP=gap(x),observed=gap(y),implied=slope*gap(x))
}
fits <- bind_rows(fit_line("CHH"),fit_line("CHG"))
print(fits)
write_precise(fits,file.path(out,"atlas_regression.tsv"))

# 5. The atlas mCH and tissue CHH cover different sets of contexts.
# Preserve the old background subtraction and its zero floor for study.
granule <- filter(ranked,Subclass=="CB Granule Glut")
stopifnot(nrow(granule)==1)
floors <- data.frame(source=c("atlas granule","evoC control"),
        measured=c(granule$mCH,mean(libraries$CHH[ctrl])),
        background=c(granule$mCCC,mean(libraries$FP[ctrl])),
        measured_CG=c(granule$mCG,mean(libraries$CG[ctrl]))) %>%
  mutate(difference=pmax(measured-background,0))
print(floors)
write_precise(floors,file.path(out,"atlas_floor.tsv"))

# 6. Display both regressions with the same axes used for the input
# values. Match the earlier fitted lines over their full 100-point grids.
points <- tidyr::pivot_longer(libraries,c(CHH,CHG),names_to="context") %>%
  mutate(context=factor(context,levels=c("CHH","CHG")),id=sub("evoC-Bap1-","",sample))
lines <- bind_rows(lapply(seq_len(nrow(fits)),function(k) {
  fp <- seq(min(libraries$FP)-.01,max(libraries$FP)+.01,length.out=100)
  data.frame(context=fits$context[k],FP=fp,predicted=fits$intercept[k]+fits$slope[k]*fp)
})) %>% mutate(context=factor(context,levels=c("CHH","CHG")))
write_precise(points,file.path(out,"atlas_points.tsv"))
write_precise(lines,file.path(out,"atlas_lines.tsv"))
annotations <- mutate(fits,context=factor(context,levels=c("CHH","CHG")),
    text=sprintf("Slope %.3f    r %.3f    R² %.3f    n = %d",slope,r,r2,n))
figure <- ggplot(points,aes(FP,value))+
  geom_line(data=lines,aes(FP,predicted),colour="#454750",linetype=2)+
  geom_point(aes(colour=condition,shape=condition),size=3)+
  ggrepel::geom_label_repel(aes(label=id),seed=50,size=2.8,max.overlaps=Inf,
      label.size=0,label.padding=grid::unit(.12,"lines"),point.padding=.4)+
  scale_shape_manual(values=c(ctrl=16,mut=15))+
  geom_text(data=annotations,aes(x=-Inf,y=Inf,label=text),inherit.aes=FALSE,hjust=-.05,vjust=1.3,size=3.2)+
  scale_y_continuous(expand=expansion(mult=c(.1,.25)))+
  scale_colour_manual(values=c(ctrl="#2166ac",mut="#b2182b"))+
  facet_wrap(~context,scales="free_y")+
  labs(title="Historical fit across eight adult libraries",x="Reported pUC19 false positives (%)",
       y="Autosomal modified cytosines (%)",colour=NULL,shape=NULL,
       caption="The original comparison used all pUC19 calls. Section 50c checks whether the result depends on 33 alignments.")+
  theme_minimal(base_size=11)+theme(legend.position="bottom",strip.text=element_text(face="bold"))
ggsave(file.path(out,"conversion_confound.pdf"),figure,device=cairo_pdf,width=10,height=5.1)
cat("Saved historical ranking, sensitivity labels and plot in",out,"\n")
