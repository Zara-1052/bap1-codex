# 61_state_mixture/figure_labels.R
# The same color denotes the same genotype or selection role on all
# three displays. Points are displaced deterministically within a group.
ink <- "#1B293A"
soft <- "#526678"
grid <- "#DAE2E9"
light_range <- "#D4E0ED"
genotype_colours <- c(Control="#18608A",Mutant="#B7462F")
atlas_colours <- c(F="#007B69",M="#7A4DA1")
atlas_labels <- c(F="F selects, M checks",M="M selects, F checks")
atac_theme <- theme_minimal(base_family="DejaVu Sans",base_size=10.7)+
  theme(text=element_text(colour=ink),axis.text=element_text(colour=ink,size=9.4),
        panel.grid.minor=element_blank(),panel.grid.major=element_line(colour=grid,linewidth=.32),
        panel.grid.major.y=element_blank(),axis.title=element_text(size=10),
        plot.title=element_text(size=11.3,face="bold",margin=margin(b=8)),plot.title.position="plot",
        plot.margin=margin(8,14,8,12),legend.position="bottom",legend.title=element_blank(),
        legend.text=element_text(size=8.8),legend.key.width=unit(14,"pt"),
        legend.margin=margin(t=3,b=0),legend.spacing.x=unit(3,"pt"))
heading <- theme(text=element_text(family="DejaVu Sans",colour=ink),plot.title=element_text(size=16,
  face="bold",margin=margin(b=5)),plot.subtitle=element_text(size=10.5,colour=soft,margin=margin(b=10)),
  plot.caption=element_text(size=9,hjust=0,colour=soft,margin=margin(t=4)),plot.margin=margin(14,20,11,14))

# Keep all 12 samples in the original order, including the three members
# of each collection × genotype cell. Short lines span the six-library mean.
sample_layout <- function(data,group) {
  index <- match(data$sample,bulk_names)
  stopifnot(!anyNA(index))
  data$gt <- ifelse(mutant[index],"Mutant","Control")
  data$month <- batch[index]
  data$middle <- group+ifelse(mutant[index],.20,-.20)
  data$y <- data$middle+ifelse(data$month=="March",-.1175,.1175)+c(-.079,0,.079)[(index-1L)%%3L+1L]
  data$mean <- ave(data$centered,data$middle,FUN=mean)
  data
}
