# Rscript verification/contacts/check_89k.R from research/R
# Compare at every underlying curve position, in PDF points. Matplotlib
# simplifies paths at 1/9 point. Allow 0.125 point including decoding.
# Allow 0.01 point in Cairo for 1/256 point rounding in axes and marks.
# Require all printed labels and category assignments exactly.
source("verification/contacts/compare.R")
folder <- "verification/contacts/iterations/89/curves"
tables <- "89_kinetics/tables"
read <- function(name) fread(file.path(tables,paste0(name,".tsv")))
paths <- read("figure_paths")
points <- read("prediction_points")
counts <- unique(points[,.(selection,n_min,n_max)])
n_labels <- counts[,paste(format(n_min,big.mark=",",trim=TRUE),
                           format(n_max,big.mark=",",trim=TRUE),sep="–")]
labels <- c(read("path_labels")$label,sprintf("%.1f",points$h),n_labels)
colours <- c(linear="747f8a",two_steps="18608a",cycle="803c72",observed="b7462f")
checks <- list()
distances <- list()
for(version in c("archive","R")) {
  drawing <- fread(file.path(folder,paste0(version,"_vectors.tsv")))
  words <- fread(file.path(folder,paste0(version,"_text.tsv")))$word
  printed <- grep("^[0-9]+[.][0-9]+%?$|^[0-9]+,[0-9]+–",words,value=TRUE)
  checks[[version]] <- check_columns(data.table(label=sort(printed)),data.table(label=sort(labels)),
                                      paste(version,"figure labels"))
  axes <- drawing[colour=="526678"]
  xaxes <- axes[y0==y1][order(x0)]
  yaxes <- axes[x0==x1][order(x0)]
  stopifnot(nrow(xaxes)==2,nrow(yaxes)==2)
  transform_x <- function(x,j) {
    limits <- if (j==1) c(69,39) else c(14,27)
    xaxes$x0[j] + (x-limits[1])/diff(limits)*(xaxes$x1[j]-xaxes$x0[j])
  }
  transform_y <- function(y,j) {
    limits <- if (j==1) c(10.7,25.5) else c(-.92,2.6)
    axis <- yaxes[j]
    max(axis$y0,axis$y1) - (y-limits[1])/diff(limits)*abs(axis$y1-axis$y0)
  }

  # Project each original data point to the nearest finite line segment.
  # A straight line can be encoded by its endpoints alone.
  closest <- function(x,y,lines) {
    dx <- lines$x1-lines$x0
    dy <- lines$y1-lines$y0
    along <- ((x-lines$x0)*dx+(y-lines$y0)*dy)/(dx^2+dy^2)
    p <- pmax(0,pmin(1,along))
    min(sqrt((x-lines$x0-p*dx)^2 + (y-lines$y0-p*dy)^2))
  }
  for (name in unique(paths$path)) {
    lines <- drawing[colour==colours[[name]] & shape=="l" & x0 < xaxes$x1[1]]
    id <- lines[,.(span=max(x1)-min(x0)),by=object][which.max(span),object]
    lines <- lines[object==id]
    stopifnot(all((lines$dashes!="[] 0")==(name=="linear")))
    curve <- paths[path==name]
    distance <- mapply(closest,transform_x(curve$total,1),transform_y(curve$h,1),
                       MoreArgs=list(lines=lines))
    record <- data.table(version,path=name,point=seq_along(distance),distance)
    distances[[paste(version,name)]] <- record
    checks[[paste(version,name)]] <- check_columns(record,copy(record)[,distance:=0],
      paste(version,name,"proximity"),"point",tolerance=if(version=="archive") .125 else .01)
  }
  # Compare the original and current plotted endpoint for every held-out
  # sex-averaged prediction and check offset, colour and category together.
  marks <- drawing[colour %in% colours & shape=="l" & x0 >= xaxes$x0[2]-.01 &
                   abs(x0-xaxes$x0[2])<.01 & y0==y1][order(y0)]
  stopifnot(nrow(marks)==9)
  target <- points[order(-y),.(colour=unname(colours[estimate]),x1=transform_x(h,2),
                               y0=transform_y(y,2))]
  checks[[paste(version,"marks")]] <- check_columns(marks,target,
         paste(version,"held-out marks"),tolerance=if (version=="archive") .0002 else .01)
  circles <- drawing[shape=="c" & index==0 & x1<xaxes$x1[1]]
  obs <- read("observed_points")
  centers <- circles[,.(x=(x0+x1)/2,y=(y0+y1)/2,colour)]
  points_A <- rbind(read("path_labels")[,.(total,h,colour="ffffff")],
                    obs[,.(total,h,colour=ifelse(stage=="P12_mut","ffffff","b7462f"))])
  expected <- points_A[,.(x=transform_x(total,1),y=transform_y(h,1),colour)]
  checks[[paste(version,"endpoints")]] <- check_columns(centers[order(colour,y)],expected[order(colour,y)],
         paste(version,"curve endpoints"),tolerance=if(version=="archive") .0002 else .01)
}
write_precise(rbindlist(distances),"verification/contacts/89k_distances.tsv")
write_comparisons(checks,"89k.tsv")
