# 16_external_rna/section_16x3_chromatin_figures.R
# Do continuous external RNA responses align with the same laboratory chromatin changes?
# Unit    A common gene association or biological library score
# Inputs  16w chromosomal resamples, laboratory scores and 16w2 control splits
# Outputs 16_external_rna/figures/16x3_*.pdf and tables/plot_16x3_*
# From research/R in cleave run   Rscript 16_external_rna/section_16x3_chromatin_figures.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
out <- "16_external_rna/tables"
figures <- "16_external_rna/figures"
dir.create(figures,recursive = TRUE,showWarnings = FALSE)
metrics <- c(ac = "H3K27ac",PC1 = "Compartment PC1",enh = "Enhancer trans preference",
             gene = "Gene trans preference",enh_gene = "Enhancer / gene preference",ub = "H2AK119ub",
             exons = "RNA",mc = "5mCG",hmc = "5hmCG",share = "5hmCG share",total = "5mCG + 5hmCG")
panels <- c("brd4","etv1","top1_2b")
split_types <- c("independent_context","with_independent_control_baseline","plus_heldout_RNA")
row <- function(x) length(metrics)+1-match(x,names(metrics))
style <- theme_minimal(base_size = 10.5)+theme(panel.grid.minor = element_blank(),panel.grid.major.y = element_blank(),
   legend.position = "bottom",legend.text = element_text(size = 9),plot.title = element_text(face = "bold",size = 11))
intervals <- function(d,labels,palette,title,axis,show_y = FALSE) {
  ggplot(d,aes(x,y,colour = factor(group,levels = 1:3)))+
    geom_vline(xintercept = 0,colour = "grey60",linetype = 2)+
    geom_errorbar(aes(xmin = low,xmax = high),width = .1,orientation = "y",linewidth = .45)+geom_point(size = 1.75)+
    scale_colour_manual(values = palette,labels = labels,name = NULL)+guides(colour = guide_legend(ncol = 1))+
    scale_y_continuous(breaks = rev(seq_along(metrics)),labels = if (show_y) unname(metrics) else NULL,
                       limits = c(.4,length(metrics)+.6))+
    labs(title = title,x = axis,y = NULL)+style
}

# 16x3.1  The earlier figure used pooled exons. Add the same views for the
# follow-up using individual counts. Both adjust for normal context. The
# last panel displays a range over 24 assignments.
for (source in c("pooled","counts")) {
  suffix <- if (source == "pooled") "" else "_raw"
  load <- function(field,large = FALSE) {
    path <- paste0("continuous_chromatin_",field,suffix,if (large) ".tsv.gz" else ".tsv")
    data.table::fread(file.path(out,path),data.table = FALSE,nThread = 1)
  }
  save <- function(x,field) readr::write_tsv(x,file.path(out,paste0("plot_16x3_",source,"_",field,".tsv")))
  values <- load("correlations") %>% filter(feature == "exons",adjustment == "independent_context")
  primary <- values %>% filter(age == "adult",population == "all",external %in% panels) %>%
    mutate(group = match(external,panels),x = pearson,y = row(outcome)+.22*(2-group),low = lo,high = hi)
  direct <- values %>% filter(external == "brd4_minus_etv1",age == "adult" | (age == "early" & population == "all")) %>%
    mutate(group = case_when(age == "early" ~ 1L,population == "all" ~ 2L,TRUE ~ 3L),
           x = pearson,y = row(outcome)+.22*(2-group),low = lo,high = hi)
  splits <- load("split_summary") %>% filter(feature == "exons",external == "brd4_minus_etv1",population == "all") %>%
    mutate(group = match(adjustment,split_types),x = median,y = row(outcome)+.22*(2-group),low = smallest,high = largest)
  save(primary,"response")
  save(direct,"difference")
  save(splits,"split")
  n <- unique(primary$n)
  outside <- unique(direct$n[direct$population == "outside_selected"])
  cat(source,n,"common genes,",outside,"outside published panels\n")
  a <- intervals(primary,c("Brd4","Etv1","Top1/2b"),c("#9B4D33","#275F81","#648253"),
                 "A    Adult associations","Partial Pearson r",TRUE)
  b <- intervals(direct,paste0(c("Early, all","Adult, all","Adult, outside panels")," (",c(n,n,outside),")"),
                 c("#44719E","#A74D32","#595959"),"B    Brd4 minus Etv1","Difference in partial r")
  c <- intervals(splits,c("Held-out responses","Add independent controls","Add held-out RNA response"),
                 c("#A74D32","#7D79A0","#254C51"),"C    Adult baseline sensitivity","Brd4 minus Etv1 r, median and range")
  title <- if (source == "pooled") "External RNA from pooled coverage" else "External RNA from individual counts"
  association <- (a | b | c)+plot_annotation(title = title,
      caption = "A and B show 95% chromosome resampling intervals. C shows the range across 24 control splits. RNA cannot adjust for itself.")
  ggsave(file.path(figures,paste0("16x3_",source,".pdf")),association,width = 12.8,height = 7.5,device = cairo_pdf)

  # 16x3.2  Center each assay within age on the control-library mean
  # Sorted offsets spread the points horizontally. Every observation and
  # its group mean are available for inspection independently of ggplot.
  libraries <- load("library_signatures",TRUE) %>%
    filter(population == "all",feature == "exons",external == "brd4_minus_etv1",outcome %in% c("ac","enh","share","mc")) %>%
    group_by(outcome,age) %>% mutate(relative = score-mean(score[genotype == 0])) %>%
    group_by(outcome,age,genotype) %>% arrange(relative,.by_group = TRUE) %>%
    mutate(center = ifelse(age == "early",1,2)+ifelse(genotype == 0,-.16,.16),
           x = center+seq(-.05,.05,length.out = n()),group_mean = mean(relative)) %>% ungroup()
  save(libraries,"libraries")
  details <- lapply(c("ac","enh","share","mc"),function(key) {
    d <- filter(libraries,outcome == key)
    group <- distinct(d,center,genotype,group_mean)
    units <- if (unique(d$units) == "points") "percentage points" else "log2"
    ggplot(d,aes(x,relative,colour = factor(genotype)))+
      geom_hline(yintercept = 0,linetype = 2,colour = "grey65")+geom_point(size = 2.6,alpha = .87)+
      geom_segment(data = group,aes(x = center-.09,xend = center+.09,y = group_mean,yend = group_mean),linewidth = .85)+
      scale_colour_manual(values = c("#557AA0","#B26345"),labels = c("Control","Bap1 mutant"),name = NULL)+
      scale_x_continuous(breaks = 1:2,labels = c("Early","Adult"),limits = c(.5,2.5))+
      labs(title = metrics[[key]],x = NULL,y = paste0("Relative score (",units,")"))+style+
      theme(panel.grid.major.y = element_line(colour = "grey91",linewidth = .3),panel.grid.major.x = element_blank())
  })
  combined <- (wrap_plots(details,ncol = 2,guides = "collect")+
      plot_annotation(title = "Brd4 minus Etv1 signatures by library",
        subtitle = paste0(title,". Scores centered on each age's control mean."))) & theme(legend.position = "bottom")
  ggsave(file.path(figures,paste0("16x3_",source,"_libraries.pdf")),combined,width = 9,height = 7.2,device = cairo_pdf)
}
