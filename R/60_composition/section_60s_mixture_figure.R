# 60_composition/section_60s_mixture_figure.R
# Does the mature reference span the observed center and flank contrast?
# Unit    A class profile, a control–mutant library pair or a fitted target estimate
# Inputs  60h,k2,n,r target profiles, fitted predictions and marker-derived weights
# Outputs 60_composition/figures/60s_adult_{sum,mod}.pdf and tables/plot_* for both releases
# From research/R in cleave run   Rscript 60_composition/section_60s_mixture_figure.R

suppressPackageStartupMessages({library(dplyr);library(ggplot2);library(patchwork)})
source("60_composition/mixture_inputs.R")
out <- "60_composition/tables"
figures <- "60_composition/figures"
dir.create(figures,showWarnings = FALSE,recursive = TRUE)
blue <- "#24527A"
orange <- "#B1442C"
teal <- "#007972"
neutral <- "#71889C"
style <- theme_minimal(base_size = 11)+theme(panel.grid.minor = element_blank(),
   plot.title = element_text(face = "bold",size = 12),legend.position = "bottom",legend.title = element_blank(),
   plot.margin = margin(9,15,7,8))
marker_specs <- c("all_tiles","primary")
release <- c(sum = "5mCG + 5hmCG",mod = "All modified CG")

# 60s.1  Enumerate the differences between every pair of reference classes
# Any mixture contrast is a weighted combination of these vectors. Scaling
# the convex hull by f limits the amount of exchanged DNA to f. A common
# additive offset cancels on subtracting higher-ATAC from lower-ATAC sites.
geometry <- function(x) {
  reference <- data.frame(cell = colnames(x),low = x[1, ],high = x[3, ],
                          center = x[1, ]-x[3, ],flank = x[2, ]-x[4, ],row.names = NULL)
  pairs <- expand.grid(from = reference$cell,to = reference$cell,stringsAsFactors = FALSE)
  donor <- match(pairs$from,reference$cell)
  recipient <- match(pairs$to,reference$cell)
  pairs$center <- reference$center[recipient]-reference$center[donor]
  pairs$flank <- reference$flank[recipient]-reference$flank[donor]
  vertices <- chull(pairs$center,pairs$flank)
  pairs$vertex <- match(seq_len(nrow(pairs)),vertices)
  outline <- bind_rows(lapply(c(1,.5,.1),function(f) {
    data.frame(exchange = f,center = f*pairs$center[vertices],flank = f*pairs$flank[vertices])
  }))
  list(classes = reference,vertices = pairs,outline = outline)
}
# 60s.2  Attach measured paired contrasts to the same axes
plot_tables <- function(kind) {
  read <- function(name) read.delim(file.path(out,paste0(name,"_",kind,".tsv")))
  ref <- read("reference_targets") %>% filter(half == "pooled")
  x <- reference_matrix(ref,atac_targets,cell_types,"calibrated")
  data <- geometry(x)
  measured <- read("lab_targets")
  measured <- measured[match(atac_targets,measured$panel), ]
  y <- as.matrix(measured[pool_labels])
  shifts <- y[,5:8]-y[,1:4]
  data$pairs <- data.frame(pair = 1:4,center = shifts[1, ]-shifts[3, ],flank = shifts[2, ]-shifts[4, ])
  granule <- read("granule_fit")
  granule <- granule[match(marker_specs,granule$spec), ]
  data$mass <- granule %>% select(spec,all_of(pool_labels),control,mutant,delta) %>%
     tidyr::pivot_longer(all_of(pool_labels),names_to = "pool",values_to = "value") %>%
     mutate(pair = as.integer(substr(pool,nchar(pool),nchar(pool))),condition = ifelse(startsWith(pool,"ctrl"),"Control","Mutant"),
            x = (match(spec,marker_specs)-1)*3+as.integer(condition == "Mutant"),
            mean = ifelse(condition == "Control",control,mutant))
  predicted <- read("mixture_predictions") %>% filter(spec %in% marker_specs,panel %in% atac_targets)
  data$responses <- bind_rows(mutate(measured,spec = "observed"),predicted) %>%
    select(panel,spec,delta,lo,hi) %>%
    mutate(x = match(panel,atac_targets)-1+.22*(match(spec,c("observed",marker_specs))-2))
  data
}

# 60s.3  Display reference levels, geometry and estimates in separate panels
# In C the lines connect separate pools matched on sex and batch. D has
# 95% t intervals for four such contrasts. It conditions on the fixed markers.
draw <- function(data,kind) {
  a <- ggplot(data$classes,aes(y = low,x = 0,colour = cell == "Granule"))+
    geom_segment(aes(xend = 1,yend = high),linewidth = .9)+geom_point(size = 2.2)+
    geom_point(aes(x = 1,y = high),size = 2.2)+
    geom_text(data = filter(data$classes,cell %in% c("Granule","Purkinje")),
              aes(x = -.05,label = cell),hjust = 1,size = 3.4)+
    geom_text(data = filter(data$classes,cell == "Endo"),aes(x = 1.05,y = high),label = "Endothelial",
              hjust = 0,size = 3.4)+
    scale_colour_manual(values = c("TRUE" = teal,"FALSE" = neutral),guide = "none")+
    scale_x_continuous(breaks = 0:1,labels = c("Lower ATAC","Higher ATAC"),limits = c(-.5,1.55))+
    scale_y_continuous(limits = c(0,74))+
    labs(title = "A    Granule cells have the lowest center values",x = NULL,y = "Reference modified CG (%)")+style
  outline <- mutate(data$outline,exchange = factor(exchange,levels = c(1,.5,.1)))
  b <- ggplot(outline,aes(center,flank))+
    geom_hline(yintercept = 0,colour = "grey60",linetype = 3)+
    geom_vline(xintercept = 0,colour = "grey60",linetype = 3)+
    geom_polygon(aes(fill = exchange,group = exchange),colour = neutral,linewidth = .4)+
    geom_point(data = data$pairs,size = 2.5,colour = orange)+
    annotate("text",x = 11,y = 5.05,label = "Four pool contrasts",hjust = 1,colour = orange,size = 3.5)+
    scale_fill_manual(values = c("#DFEAF1","#B3CEDD","#63889F"),
                      labels = c("100%","50%","10%"),name = "Maximum exchange")+
    coord_cartesian(xlim = c(-30,30),ylim = c(-5,5.8),expand = FALSE)+
    labs(title = "B    The measured shifts fall outside the model",x = "Center contrast (pp)",y = "Flank contrast (pp)")+
    style+theme(legend.title = element_text(size = 9),legend.text = element_text(size = 9))
  averages <- distinct(data$mass,x,condition,mean)
  labels <- distinct(data$mass,spec,delta) %>% mutate(x = ifelse(spec == "primary",3.5,.5))
  c <- ggplot(data$mass,aes(x,value,colour = condition))+
    geom_vline(xintercept = 2,colour = "grey80")+
    geom_line(aes(group = interaction(spec,pair)),colour = "#A6B5C1",linewidth = .65)+
    geom_segment(data = averages,aes(x = x-.22,xend = x+.22,y = mean,yend = mean),linewidth = 1)+
    geom_point(size = 2.8)+
    geom_text(data = labels,aes(x,92,label = sprintf("%+.1f pp",delta)),inherit.aes = FALSE,
              fontface = "bold",size = 3.8)+
    scale_colour_manual(values = c(Control = blue,Mutant = orange))+
    scale_x_continuous(breaks = c(.5,3.5),labels = c("All eligible tiles","Away from peaks"),limits = c(-.55,4.55))+
    coord_cartesian(ylim = c(71,93))+
    labs(title = "C    Marker choice changes the inferred shift",x = NULL,y = "Fitted granule weight (%)")+style
  d <- ggplot(data$responses,aes(x,delta,colour = spec))+
    geom_hline(yintercept = 0,colour = "grey55")+
    geom_errorbar(aes(ymin = lo,ymax = hi),width = .11,linewidth = .7)+geom_point(size = 2.4)+
    scale_colour_manual(values = c(observed = orange,all_tiles = neutral,primary = teal),
       breaks = c("observed","all_tiles","primary"),labels = c("Observed","All tiles","Away from peaks"))+
    scale_x_continuous(breaks = 0:3,labels = c("Lower ATAC\ncenter","Lower ATAC\nflanks",
                                                   "Higher ATAC\ncenter","Higher ATAC\nflanks"))+
    coord_cartesian(ylim = c(-4.5,15.8))+
    labs(title = "D    Both fits miss the observed changes",x = NULL,y = "Mutant minus control (pp)")+
    style+theme(axis.text.x = element_text(size = 9))
  ((a | b)/(c | d))+plot_annotation(title = paste("Adult nuclear composition and",release[[kind]]),
     subtitle = "3,782 lower-ATAC and 8,266 higher-ATAC loci. The reference contains 391 nuclei in 12 mature classes.",
     caption = paste("B subtracts the higher-ATAC change from the lower-ATAC change. Shading shows possible mixtures of the reference classes.",
                     "D shows 95% intervals over four DNA pool contrasts matched by sex and sequencing batch. pp denotes percentage points.",sep = "\n"),
     theme = theme(plot.title = element_text(face = "bold",size = 16),plot.caption = element_text(hjust = 0,size = 10)))
}
for (kind in names(release)) {
  data <- plot_tables(kind)
  for (key in names(data)) {
    readr::write_tsv(data[[key]],file.path(out,paste0("plot_",key,"_",kind,".tsv")),num_threads = 1)
  }
  figure <- file.path(figures,paste0("60s_adult_",kind,".pdf"))
  ggsave(figure,draw(data,kind),width = 12.4,height = 8.6,device = cairo_pdf)
  cat("Saved",figure,"and",length(data),"plot tables\n")
}
