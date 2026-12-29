# 34_regional/figure_values.R
# Original ten-significant-digit handoff and the labels shared across
# the three regional figures. Keep signs on nonzero rounded changes.
source("33_compartments/switch_rna.R")
ink <- "#1e3040"
blue <- "#235d91"
rust <- "#bb4929"
purple <- "#7e5094"
green <- "#14776e"
text_alt <- "#415666"
ramp <- c("#18466c","#4685b0","#b5d2e3","#f6f6f2","#f3c9b4","#d77a4f","#9f321c")
cg_colours <- c(total = ink,hmc = blue,mc = rust)
cg_labels <- c(total = "5mCG + 5hmCG",hmc = "5hmCG",mc = "5mCG")
effect_label <- function(x,digits = 2L) {
    labels <- sprintf(paste0("%+.",digits,"f"),x)
    labels[abs(x) < .5 * 10^(-digits)] <- sprintf(paste0("%.",digits,"f"),0)
    sub("^-","−",labels)
}
axis_theme <- theme_minimal(base_size = 11,base_family = "DejaVu Sans") +
    theme(panel.grid = element_blank(),axis.text = element_text(colour = text_alt),
          plot.title = element_text(size = 11.5,face = "bold",colour = ink),
          plot.subtitle = element_text(size = 9.5,colour = text_alt,margin = margin(b = 8)),
          plot.title.position = "plot",axis.title = element_text(size = 10,colour = ink),
          legend.title = element_blank(),legend.text = element_text(size = 9),legend.position = "bottom",
          legend.box.margin = margin(-3,0,0,0),plot.margin = margin(8,10,8,10))
page_theme <- theme(plot.title = element_text(family = "DejaVu Sans",size = 18,face = "bold",colour = ink),
    plot.subtitle = element_text(family = "DejaVu Sans",size = 11,colour = text_alt, margin = margin(b = 8)),
    plot.caption = element_text(family = "DejaVu Sans",size = 9.5,hjust = 0,colour = text_alt,lineheight = 1.25),
    plot.margin = margin(12,15,10,15))
