# Rscript verification/contacts/check_30i233c4.R
# See decode_30i233c4.py for the unmodified paths. The decoder returns
# single precision coordinates up to 300 pt. Allow 5e-5 pt, which covers
# rounding of both the reference frame and the rendered point at 256 pt.
# Text, color, membership, counts, ordering and direction are exact.
source("verification/contacts/compare.R")
root <- "verification/contacts"
drawing <- fread(file.path(root,"30i233c4_paths.tsv"))
arms <- fread("30_loops/tables/arm_bars.tsv",colClasses=c(text="character"))
bars <- fread("30_loops/tables/fate_bars.tsv",colClasses=c(text="character"))
curves <- fread("33_compartments/tables/half_violin_curves.tsv")
stats <- fread("33_compartments/tables/half_violin_labels.tsv")
text_rows <- function(panel) readLines(file.path(root,paste0("30i233c4_",panel,".txt")))
test <- list()

# Each rectangle is serialized in plotting order, first the background,
# then the panel frame, then class-major rectangles in the two panels.
ref <- drawing[panel=="2C" & path %in% 2:25]
frame <- drawing[panel=="2C" & path==1L]
stopifnot(nrow(frame)==1L,nrow(ref)==24L,all(ref$kind=="re"))
project <- function(x) frame$x1+(frame$x2-frame$x1)*x/100
actual <- arms[rule=="lab"][order(class_index,row)]
stopifnot(all(actual$fill==ref$paint),all(diff(ref$y1[1:3])<0))
test$composition <- check_columns(data.table(left=project(actual$left),right=project(actual$right)),
    ref[,.(left=x1,right=x2)],"Figure 2C arm widths",tolerance=5e-5)
text <- text_rows("2C")
totals <- unique(actual[,.(row,direction,loops)])[order(row)]
axis_labels <- sprintf("%s (n=%d)",totals$direction,totals$loops)
stopifnot(identical(grep("[(]n=",text,value=TRUE),axis_labels))
printed <- text[seq(match(tail(axis_labels,1L),text)+1L,match("Anchor-type composition of differential loops",text)-1L)]
stopifnot(identical(printed,actual$text[nzchar(actual$text)]))
ref <- drawing[panel=="2F" & path %in% 2:16]
frame <- drawing[panel=="2F" & path==1L]
stopifnot(nrow(frame)==1L,nrow(ref)==15L,all(ref$kind=="re"))
project <- function(y) frame$y2-(frame$y2-frame$y1)*y/108
actual <- bars[rule=="lab"][order(order_index,column)]
stopifnot(all(actual$fill==ref$paint),all(diff(ref$x1[1:5])>0))
test$fates <- check_columns(data.table(bottom=project(actual$bottom),top=project(actual$top)),
    ref[,.(bottom=y2,top=y1)],"Figure 2F loop fractions",tolerance=5e-5)
text <- text_rows("2F")
stopifnot(identical(grep("^[0-9]+%$",text,value=TRUE),actual$text[nzchar(actual$text)]),
          identical(grep("^n=",text,value=TRUE),paste0("n=",actual$loops[1:5])))

# The earlier class graphics are preserved as text. Every percentage was
# checked there in check_30ij.R. Check the two independent reconstructions
# before inferring the historical rectangle geometry.
for (version in c("dec19","later_lab")) {
    folder <- file.path("31_panels/historical/staging",version)
    choice <- if (version=="dec19") "historical" else "lab"
    d <- arms[rule==choice]
    comp <- dcast(d,class~direction,value.var="percent")
    values <- fread(file.path(folder,"F2C_anchor_type_composition.tsv"))
    test[[paste(version,"C")]] <- check_columns(comp,values,paste(version,"2C"),"class",tolerance=1e-12)
    d <- bars[rule==choice]
    fate <- dcast(d,class+loops~direction,value.var="percent")
    setnames(fate,c("class","loops","lost","below_cutoff","gained"),
             c("loop_class","n","pct_lost","pct_invariant","pct_gained"))
    values <- fread(file.path(folder,"F2F_loop_fate_by_class.tsv"))
    test[[paste(version,"F")]] <- check_columns(fate,values,paste(version,"2F"),"loop_class",
                 fields=names(fate),tolerance=1e-12,exact="n")
}
# In Figure 4G the frame spans two ages separated by one x unit.
# The x range is 1 plus 0.82 for the two halves plus an outer 5% margin
# on each side. The y limits in the original notebook are -1.75 and 2.35.
for (name in c("4G_initial","4G_revised","4G_current")) {
    earlier <- name=="4G_initial"
    version_id <- if (earlier) "historical" else "corrected"
    points <- drawing[panel==name]
    frame <- points[path==1L]
    x_axis <- function(x) (frame$x1+frame$x2)/2+(frame$x2-frame$x1)*(x-.5)/(1.82*1.1)
    y_axis <- function(y) frame$y2-(frame$y2-frame$y1)*(y+1.75)/4.1
    text <- text_rows(name)
    limits <- stats[version==version_id][order(center,side)]
    stopifnot(identical(grep("^(up|down) [0-9]",text,value=TRUE),limits$text))
    test[[paste(name,"medians")]] <- check_columns(
           limits[,.(x1=x_axis(center),x2=x_axis(end),y1=y_axis(median_pc1),y2=y_axis(median_pc1))],
           points[path %in% 16:19,.(x1,x2,y1,y2)],paste(name,"median lines"),tolerance=5e-5)
    for (i in seq_len(4L)) {
        key <- limits[i]
        actual <- curves[version==version_id & group==key$group & timepoint==key$timepoint][order(vertex)]
        reference <- points[path==i+1L]
        stopifnot(nrow(reference)==200L,all(reference$kind=="l"),
                  all(reference$paint==actual$fill),all(actual$vertex==1:200))
        test[[paste(name,i)]] <- check_columns(actual[,.(x2=x_axis(x_plot),y2=y_axis(pc1))],
              reference[,.(x2,y2)],paste(name,key$timepoint,key$group),tolerance=5e-5)
    }
}
write_comparisons(test,"30i233c4.tsv")
