# From research/R   Rscript verification/rna/check_65p18.R
source("verification/rna/meth_panel_checks.R")
original <- read_npz(file.path(capture5,"panels.npz"))
profile <- read5("figure_profiles")
bars <- subset(read5("figure_bars"),version=="historical")
rates <- subset(read5("figure_deciles"),version=="input")
panels <- list()
for (j in 0:1) {
  mark <- c("5mC","5hmC")[j+1L]
  for (i in 0:1) {
    group <- c("All tested","q < 0.05")[i+1L]
    d <- profile[profile$mark==mark & profile$subset==group,]
    key <- paste0("panel",j,"_bar",i)
    panels[[key]] <- part4(key,as.matrix(d[c("x","y")]),original[[key]])
  }
  key <- paste0("panel",j,"_line0")
  panels[[key]] <- part4(key,cbind(c(0,0),c(0,1)),original[[key]])
}
for (i in seq_len(nrow(bars))) {
  key <- paste0("panel2_bar",i-1)
  x <- bars[i,]
  panels[[key]] <- part4(key,c(x$x-x$width/2,x$width,x$display),original[[key]],1e-12)
}
for (i in 0:1) {
  key <- paste0("panel3_line",i)
  d <- rates[rates$direction==c("Down","Up")[i+1L],]
  panels[[key]] <- part4(key,as.matrix(d[c("decile","display")]),original[[key]])
}
arrays5(panels,"18")
