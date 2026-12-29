# 54_biochemical_review/section_54b05_tet3_figure.R
# Can ACE gain favor the other strand when WGBS loss is similar?
# Unit    A pair of six-base sequences or one early and one late library.
# Inputs  The 54e03 expanded island exclusion and its nine endpoint pairings.
# Outputs tables/tet_plot.tsv, tet_labels.tsv and figures/tet.pdf and tet.png.
# From research/R in mariner_env run
# Rscript 54_biochemical_review/section_54b05_tet3_figure.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
source("54_enzyme_controls/enzyme_inputs.R")
chapter <- "54_biochemical_review"
tables <- file.path(chapter,"tables")
figures <- file.path(chapter,"figures")
dir.create(figures,recursive=TRUE,showWarnings=FALSE)
interval_hours <- 12
mask <- "expanded_nonCGI"
cores <- c("ACGA","CCGA","CCGT")
colours <- c(ACGA="#006c78", CCGA="#7853a4", CCGT="#ac440e")
ink <- "#142a3e"

# 1. For ACE a positive rate means greater gain. WGBS has already
# been oriented so a positive rate means greater loss. Convert both
# rates to a percentage-point difference over their own 12 h window.
rates <- read_control(paste0("rates/",mask,".tsv"))
only_one_side <- rates %>%
  filter(mcgw_minus_rc==1L) %>%
  mutate(core=substr(hexamer,2,5),other=substr(rc,2,5))
stopifnot(nrow(only_one_side)==48L,setequal(only_one_side$core,cores))
dots <- only_one_side %>%
  select(core,other,hexamer,rc,WGBS=WGBS_minus_rc_pp_per_h,ACE=ACE_minus_rc_pp_per_h) %>%
  tidyr::pivot_longer(c(WGBS,ACE),names_to="assay",values_to="rate") %>%
  transmute(assay,core,other,kind="hexamer",name=hexamer,rc,
            difference_pp=interval_hours*rate)
print(filter(dots,assay=="ACE",core=="CCGT"))

# 2. Each square uses only one library at either endpoint. The
# nine choices reuse six libraries. Their average must recover the
# line through the 16 equally weighted word pairs.
library_means <- read_control("rates/quartets.tsv") %>%
  filter(scope==mask,quartet %in% cores) %>%
  transmute(assay,core=quartet,other=reverse_word(quartet),
            kind=ifelse(libraries=="mean","summary","two_libraries"),
            name=libraries,rc=NA_character_,difference_pp=interval_hours*mean_pp_h)
plot_data <- bind_rows(dots,library_means) %>%
  arrange(match(assay,c("WGBS","ACE")),match(core,cores),kind,name,.locale="C") %>%
  mutate(group=match(core,cores)-1L)
labels <- plot_data %>% group_by(assay,core,group) %>% summarise(
   n_words=sum(kind=="hexamer"),n_pairs=sum(kind=="two_libraries"),
   mean_pp=mean(difference_pp[kind=="hexamer"]),
   pair_mean=mean(difference_pp[kind=="two_libraries"]),
   reported=difference_pp[kind=="summary"],
   positive=sum(difference_pp[kind=="hexamer"]>0),
   top=max(0,difference_pp[kind=="hexamer"]),
   .groups="drop") %>%
  mutate(label=sprintf("%+.2f",mean_pp),
         text_y=top+ifelse(assay=="WGBS",0.65,0.95))
stopifnot(all(labels$n_words==16),all(labels$n_pairs==9),
          max(abs(labels$reported-labels$mean_pp))<1e-12,
          max(abs(labels$pair_mean-labels$mean_pp))<1e-12)
print(labels)

# 3. Horizontal offsets follow alphabetical word or library order.
# A negative group still receives its label above the zero line.
plot_data <- plot_data %>% group_by(assay,core,kind) %>%
  mutate(x=group+switch(first(kind),
      hexamer=seq(-.29,.045,length.out=n()),
      two_libraries=seq(.145,.31,length.out=n()),summary=-.12)) %>% ungroup()
write_precise(plot_data,file.path(tables,"tet_plot.tsv"))
write_precise(labels,file.path(tables,"tet_labels.tsv"))

# The plotting block can be rerun from just the two saved tables.
plot_data <- read.delim(file.path(tables,"tet_plot.tsv"))
labels <- read.delim(file.path(tables,"tet_labels.tsv"),colClasses=c(label="character"))
panel <- function(chemistry,title,ticks,limits) {
  d <- filter(plot_data,assay==chemistry)
  bars <- filter(labels,assay==chemistry)
  ggplot() +
    geom_hline(yintercept=0,colour="#5e7181",linewidth=.45) +
    geom_point(data=filter(d,kind=="hexamer"),aes(x,difference_pp,colour=core),
               shape=16,size=2.2,alpha=.76) +
    geom_point(data=filter(d,kind=="two_libraries"),aes(x,difference_pp),
               size=2.1,shape=0,stroke=.6,colour=ink) +
    geom_segment(data=bars,aes(x=group-.32,xend=group+.08,y=mean_pp,yend=mean_pp),
                 colour=ink,linewidth=.75) +
    geom_text(data=bars,aes(group-.12,text_y,label=label),colour=ink,
              size=3.7,vjust=0,fontface="bold") +
    scale_colour_manual(values=colours,guide="none") +
    scale_x_continuous(limits=c(-.52,2.52),expand=c(0,0),breaks=0:2,
             labels=paste(cores,"−",reverse_word(cores))) +
    scale_y_continuous(breaks=ticks,limits=limits,expand=c(0,0)) +
    labs(title=title,x=NULL,y="Difference in change (percentage points)") +
    theme_minimal(base_size=11) +
    theme(panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),
          panel.grid.major.y=element_line(colour="#e2e6ea",linewidth=.35),
          axis.line=element_line(colour="#c0cbd4",linewidth=.35),
          axis.text=element_text(colour=ink,size=10),axis.title=element_text(colour=ink,size=10),
          plot.title=element_text(colour=ink,face="bold",size=11.5,margin=margin(b=10)),
          plot.margin=margin(10,7,5,7))
}
loss <- panel("WGBS","A    Loss of WGBS protection, 6 to 18 h",seq(-4,12,4),c(-5.8,12.9))
gain <- panel("ACE","B    Gain of ACE protection, 0 to 12 h",seq(-12,24,6),c(-15.5,27.5))
figure <- (loss | gain) + plot_annotation(
  title="TET3 induction in mouse embryonic stem cells",
  subtitle="Each contrast subtracts the reverse complement from the strand matching [AC]CG[AT].",
  caption=paste("Dots show 16 sequence pairs. Lines and labels give their means.",
                "Squares show the nine choices of one library per endpoint. These choices share libraries.",
                "Ravichandran et al. (2022), GSE159205 and GSE199083. Calls outside CpG islands. Vertical scales differ.",
                sep="\n"),
  theme=theme(plot.background=element_rect(fill="white",colour=NA),
       plot.margin=margin(13,18,12,18),
       plot.title=element_text(colour=ink,face="bold",size=17,margin=margin(b=7)),
       plot.subtitle=element_text(colour=ink,size=11,margin=margin(b=7)),
       plot.caption=element_text(hjust=0,colour=ink,size=10,lineheight=1.3,margin=margin(t=12))))
ggsave(file.path(figures,"tet.pdf"),figure,width=10.6,height=5.8,device=grDevices::cairo_pdf)
ggsave(file.path(figures,"tet.png"),figure,width=10.6,height=5.8,dpi=185,bg="white")
cat("Saved",nrow(plot_data),"plot rows and",nrow(labels),"labels in",tables,
    "and both renderings in",figures,"\n")
