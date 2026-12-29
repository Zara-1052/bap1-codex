# Rscript verification/contacts/check_97d15.R from research/R
# Exact coordinate, orientation, display string and caption comparisons
# for the two earlier HTML figures and the chart reconstructed in R.
source("verification/contacts/compare.R")
suppressPackageStartupMessages(library(xml2))
folder <- "97_contact_discussion"
files <- c(meeting="../astra-bap1/BAP1-lab-meeting.html",summary="../astra-bap1/BAP1-lab-summary.html",
           rebuilt=file.path(folder,"figures/early_comparison.svg"))
tables <- file.path(folder,"tables/early")
read <- function(file,columns) fread(file.path(tables,file),colClasses=columns)
axis <- read("axis.tsv",c(label="character"))
geometry <- read("geometry.tsv",c(ratio="character"))
notes <- read("notes.tsv",c(control_text="character",mutant_text="character"))
n_pairs <- nrow(fread(file.path(tables,"pairs.tsv")))
checks <- graphics <- panels <- ticks <- list()
numbers <- function(x) as.numeric(regmatches(x,gregexpr("-?[0-9]+(?:[.][0-9]+)?",x,perl=TRUE))[[1]])
axis_headers <- c("Measurement","Age contrast in mutants / controls","Ratio","Equal age contrasts")
as_label <- function(x) as.numeric(xml_attr(x,"x"))

for (name in names(files)) {
  file <- files[[name]]
  cat(name,digest::digest(file=file,algo="sha256"),"\n")
  fresh <- name=="rebuilt"
  if (fresh) {
    doc <- xml_ns_strip(read_xml(file))
    frame <- xml_root(doc)
    chart <- xml_find_first(frame,"./g")
    stopifnot(xml_attr(frame,"viewBox")=="0 0 1040 314")
  } else {
    doc <- read_html(file,encoding="UTF-8")
    svg <- xml_find_all(doc,"//svg")
    roles <- if (name=="meeting")
      c("logo","illustrative tracks","workspace","quantitative","decision diagram") else
      c("workspace","quantitative","decision diagram")
    stopifnot(length(svg)==length(roles),length(xml_find_all(doc,"//img|//canvas"))==0L)
    graphics[[name]] <- data.table(sequence=seq_along(svg),role=roles,viewBox=xml_attr(svg,"viewbox"),
       description=ifelse(is.na(xml_attr(svg,"aria-label")),xml_text(xml_find_first(svg,"./desc")),
                          xml_attr(svg,"aria-label")))
    chart <- svg[[which(roles=="quantitative")]]
    stopifnot(xml_attr(chart,"viewbox")=="0 0 1040 314",
       xml_attr(chart,"aria-labelledby")=="chartTitle chartText")
    frame <- chart
    if (name=="meeting") {
      stopifnot(grepl("not experimental data",graphics[[name]]$description[2],fixed=TRUE))
      text <- xml_text(xml_find_first(doc,"//section[@id='comparison']/div/p"))
      rows <- xml_find_all(doc,"//section[@id='comparison']//tbody/tr")
      fields <- lapply(rows,function(e) xml_text(xml_find_all(e,"./td")))
      source_notes <- as.data.table(do.call(rbind,fields))
      setnames(source_notes,c("label","control_text","mutant_text","interval_text"))
      for(column in c("control_text","mutant_text"))
        set(source_notes,j=column,value=gsub("−","-",source_notes[[column]]))
      checks$notes <- check_columns(notes,source_notes,"all signed shifts and ratio bounds","label")
      stopifnot(grepl("DNA changes in percentage points. Hi-C rows use PC1 units and log₂ contact ratio.",
         xml_text(xml_find_first(doc,"//section[@id='comparison']//div[@class='ref']")),fixed=TRUE))
    } else {
      text <- xml_text(xml_find_first(doc,"//h2[@id='matched']/following-sibling::p[1]"))
      sentence <- xml_text(xml_find_first(doc,"//h2[@id='matched']/following-sibling::p[3]"))
      printed <- regmatches(sentence,gregexpr("[0-9][.][0-9]{2}",sentence))[[1]]
      stopifnot(identical(printed,geometry$ratio))
    }
    stopifnot(grepl(paste(n_pairs,"pairs"),text,fixed=TRUE))
    desc <- xml_text(xml_find_first(frame,"./desc"))
    stopifnot(identical(regmatches(desc,gregexpr("[0-9][.][0-9]{2}",desc))[[1]],geometry$ratio))
  }

  # The vertical strokes and their tick labels have independent x
  # coordinates. Check the numeric labels, line spans and reference dash.
  path <- xml_find_all(chart,"./path")
  words <- xml_find_all(chart,"./text")
  stopifnot(identical(xml_text(words[c(1,2,3,11)]),axis_headers),
            identical(as_label(words[c(1,2,3,11)]),c(26,327,1007,718)))
  marks <- words[4:10]
  grid <- t(vapply(xml_attr(path,"d"),numbers,numeric(3)))
  dashed <- xml_attr(path,"stroke-dasharray")
  marked <- data.table(label=xml_text(marks),value=as.numeric(xml_text(marks)),x=grid[,1],
       top=grid[,2],bottom=grid[,3],reference=!is.na(dashed))
  stopifnot(all(as_label(marks)==marked$x),all(as.numeric(xml_attr(marks,"y"))==278),
            identical(dashed[marked$reference],"6 4"),all(diff(marked$x)>0))
  checks[[paste(name,"axis")]] <- check_columns(axis,marked,paste(name,"axis"))
  ticks[[name]] <- marked

  # A whisker contains two vertical caps and the horizontal stroke.
  # Check the coincident endpoints as well as the circle and ordinate.
  groups <- xml_find_all(chart,"./g[@transform]")
  row <- function(element) {
    parts <- xml_find_all(element,"./text")
    marker <- xml_find_first(element,"./circle")
    line <- xml_find_first(element,".//path")
    points <- numbers(xml_attr(line,"d"))
    stopifnot(length(points)==9,points[1]==points[4],points[6]==points[7],
       points[5]==0,all(points[c(2,3,8,9)]==c(-8,8,-8,8)),
       identical(as_label(parts),c(33,1007)))
    position <- numbers(xml_attr(element,"transform"))
    stopifnot(position[1]==0)
    colour <- xml_attr(marker,"fill")
    if(!fresh) colour <- switch(colour,"var(--accent)"="#2e6b8a","var(--sea)"="#14776f")
    data.table(label=xml_text(parts[1]),y=position[2],lower=points[1],upper=points[6],
         x=as.numeric(xml_attr(marker,"cx")),radius=as.numeric(xml_attr(marker,"r")),
         cap=points[3],ratio=xml_text(parts[2]),colour=colour)
  }
  panels[[name]] <- rbindlist(lapply(groups,row))
  checks[[paste(name,"estimates")]] <- check_columns(geometry,panels[[name]],paste(name,"point and whiskers"))
}
write_precise(rbindlist(graphics,idcol="source"),"verification/contacts/97d15_illustrations.tsv")
write_precise(rbindlist(panels,idcol="source"),"verification/contacts/97d15_marks.tsv")
write_precise(rbindlist(ticks,idcol="source"),"verification/contacts/97d15_axis.tsv")
write_comparisons(checks,"97d15.tsv")
