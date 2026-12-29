# Match the late manuscript SVG coordinates after transforming by the
# recorded clip rectangle. Labels use six printed decimals in points,
# a known 1e-6 absolute rounding bound for two transformed coordinates.
source("verification/contacts/trans_checks.R")
suppressPackageStartupMessages(library(xml2))
figures <- file.path(hic_root,"paper/Figure7_ring1b/figures")
svg <- read_xml(file.path(figures,"F7H_ring1b_circos.svg"),options="NONET")
x <- xml_ns_strip(svg)
clip <- xml_find_first(x,".//clipPath/rect")
width <- as.numeric(xml_attr(clip,"width"))
radius <- width/3
cx <- as.numeric(xml_attr(clip,"x"))+width/2
cy <- as.numeric(xml_attr(clip,"y"))+width/2
elements <- xml_find_all(x,".//g[@id='axes_1']/g/path")
style <- xml_attr(elements,"style")
geometry <- xml_attr(elements,"d")
chords <- grepl(" Q ",geometry,fixed=TRUE) | grepl("Q ",geometry,fixed=TRUE)
bands <- grepl("stroke-width: 0.3;",style,fixed=TRUE) & grepl("C ",geometry,fixed=TRUE)
extract <- function(text) {
    values <- regmatches(text,gregexpr("[-+]?[0-9]+[.]?[0-9]*",text))
    do.call(rbind,lapply(values,as.numeric))
}
measure <- function(style,field) sub(paste0(".*",field,": ([^;]+).*"),"\\1",style)
positions <- extract(geometry[chords])
stopifnot(ncol(positions)==6L)
applied <- style[chords]
reference <- data.table(x1=positions[,1L],y1=positions[,2L],cx=positions[,3L],cy=positions[,4L],
            x2=positions[,5L],y2=positions[,6L],color=measure(applied,"stroke"),
            width=as.numeric(measure(applied,"stroke-width")),opacity=as.numeric(measure(applied,"opacity")))
source <- fread(file.path(out,"chords.tsv.gz"))[policy=="installed"]
# The source table has control coordinates named cx and cy, so use
# parent values explicitly when converting every x and y coordinate.
a <- copy(source[,.(x1,y1,cx,cy,x2,y2,color,width,opacity)])
for (field in c("x1","cx","x2")) set(a,j=field,value=cx+radius*a[[field]])
for (field in c("y1","cy","y2")) set(a,j=field,value=cy-radius*a[[field]])
match <- vapply(seq_len(nrow(reference)),function(i) {
    which.min((a$x1-reference$x1[i])^2+(a$y1-reference$y1[i])^2)
},1L)
stopifnot(length(match)==nrow(a),!anyDuplicated(match))
order <- data.table(svg=seq_along(match),script=source$order[match],row=source$row[match],
             original_width=reference$width, actual_width=a$width[match])
write_precise(order,"verification/contacts/39u_draw_order.tsv")
stopifnot(all(order$svg==order$script))
tests <- list()
tests$edges <- check_columns(a[match],reference,"Figure 7H chords",tolerance=1.01e-6)
source_band <- fread(file.path(out,"sectors.tsv"))[policy=="installed"]
observed <- data.table(x=cx+1.085*radius*cos(source_band$left),
                 y=cy-1.085*radius*sin(source_band$left),color=source_band$color)
coordinates <- extract(sub("C .*","",geometry[bands]))
reference <- data.table(x=coordinates[,1L],y=coordinates[,2L],color=measure(style[bands],"fill"))
tests$sectors <- check_columns(observed,reference,"RING1B sectors",tolerance=1.01e-6)
fig <- "39_trans/figures"
for (rule in c("q_file","installed","single","actual_grid")) {
    for (prefix in c("ring","contacts")) {
        path <- file.path(fig,paste0(prefix,"_",rule,".pdf"))
        text <- paste(system2("pdftotext",c("-layout",path,"-"),stdout=TRUE),collapse=" ")
        labels <- if (prefix=="ring") c("RING1B","degree plus six","weaker","stronger") else
           c("Control development","P13 genotype","Adult genotype","Change in mean endpoint PC1")
        stopifnot(all(vapply(labels,function(s) grepl(s,text,fixed=TRUE),TRUE)))
    }
}
write_comparisons(tests,"39u.tsv")
