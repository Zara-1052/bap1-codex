# Confirm all 25 central and surround summaries against the December
# snapshot and the earlier nine-pixel H2AK119ub table. The largest
# element is an accumulated chromosome-pair O/E. Allow 1e-10 absolute.
source("verification/contacts/trans_checks.R")
source("39_trans/saddle_inputs.R")
source <- fread(file.path(snap,"F6C.csv"))
new <- fread(file.path(folder,"focus_versions.tsv"))
tests <- list()
keys <- c("tp","mark","toppct")
tests$current <- check_columns(new,source,"Figure 6C",keys,exact="n_anchors",tolerance=1e-10)
old <- fread(file.path(hic_root,"paper/Figure6_strong_cPcG/results/focal_breadth_gallery.csv"))
previous <- new[mark=="K119ub",.(tp,mark,toppct,focal_oe_ctrl=original_oe_ctrl,focal_oe_mut=original_oe_mut,
              focal_log2=original_log2,surround_oe_ctrl,surround_oe_mut,surround_log2)]
tests$previous <- check_columns(previous,old,"earlier nine-pixel H2AK119ub",keys,tolerance=1e-10)
cells <- rbindlist(lapply(samples$id,function(name) fread(file.path(folder,paste0(name,"_pileups.tsv")))))
stopifnot(nrow(cells)==25L*2L*17L^2,all(cells$pairs>0))
y <- cells[,.(central=mean_oe[row==0L & column==0L],
              nine=mean(mean_oe[abs(row)<=1L & abs(column)<=1L]),
              ring=mean(mean_oe[abs(row)>3L | abs(column)>3L])),by=c(keys,"cond")]
wide <- dcast(y,tp+mark+toppct~cond,value.var=c("central","nine","ring"))
direct <- rbindlist(lapply(c("central","nine","ring"),function(name) {
    value <- log2(wide[[paste0(name,"_mut")]]/wide[[paste0(name,"_ctrl")]])
    cbind(wide[,..keys],region=name,effect=value)
}))
plot <- fread(file.path(folder,"focus_plot.tsv"))
plot[, region := c("Central pixel"="central","Central 3 × 3"="nine","Surround"="ring")[region]]
tests$plot <- check_columns(plot,direct,"plot data",c(keys,"region"),tolerance=1e-12)
file <- "39_trans/figures/focal_breadth.pdf"
text <- paste(system2("pdftotext",c("-layout",file,"-"),stdout=TRUE),collapse=" ")
stopifnot(all(vapply(c("H2AK119ub","H3K27me3","RING1B","Central pixel","Surround"),
              function(s) grepl(s,text,fixed=TRUE),TRUE)))
write_comparisons(tests,"39v.tsv")
