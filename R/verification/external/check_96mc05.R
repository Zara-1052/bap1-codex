# Rscript verification/external/check_96mc05.R
# Compare the printed labels and independent vector geometry. Two-decimal
# endpoints allow 0.005 drawing units only. Retain discrepancies even if
# too small to change a printed value. Do not alter the earlier figure.
suppressPackageStartupMessages({
  library(xml2)
  library(dplyr)
})
source("shared/precision.R")
old <- "../discussion/methylation-model"
out <- "96_matched_centers/tables"
fetch <- function(x) read.delim(file.path(out,paste0(x,".tsv")))
svg <- function(stem) xml_ns_strip(read_xml(file.path(old,paste0(stem,".svg"))))
paths <- function(x,query) xml_attr(xml_find_all(x,query),"d")
numbers <- function(lines,pattern="[0-9]+[.][0-9]+") {
    as.numeric(unlist(regmatches(lines,gregexpr(pattern,lines))))
}
coords <- function(picture,item,unit,measured,drawn,scale) {
    stopifnot(length(measured)==length(drawn))
    data.frame(picture,item,unit,measured,drawn,delta_units=drawn-measured,
               delta_points=(drawn-measured)/scale,within_print_precision=abs(drawn-measured)<=.005000001)
}
both <- svg("BAP1-WT-vs-KO")
detail <- svg("BAP1-methylation")
overview <- svg("BAP1-working-model")
bars <- fetch("drawing_bars")
marks <- fetch("chromatin_by_group")
steps <- fetch("drawing_intervals")
lines <- fetch("drawing_lines")
chem <- fetch("drawing_long_genes")
regions <- fetch("regional_correlations")
changes <- read.delim("96_gene_development/tables/genotype_changes.tsv")
signed <- function(x,digits=2L) sub("-","−",sprintf("%+.*f",digits,x),fixed=TRUE)
number_text <- function(x) {
    t <- xml_text(xml_find_all(x,"//text"))
    unlist(regmatches(t,gregexpr("[+−]?[0-9]+[.][0-9]+%?",t)))
}
check_strings <- function(label,doc,expected) {
    printed <- number_text(doc)
    stopifnot(length(expected)==length(printed))
    data.frame(label,index=seq_along(expected),expected,printed,agree=expected==printed)
}
# All three adult chromatin labels refer to the central 1 kb. The label
# shared by the two panels is tested independently for each group.
ub <- filter(marks,field=="center1k_adult_ub_D")
stopifnot(length(unique(signed(ub$value,3L)))==1L)
same <- signed(ub$value[1],3L)
positions <- list()
wt_labels <- same
for (arm in c("KR","Ac")) {
    sel <- filter(marks,group==arm)
    name <- paste0("center1k_adult_",c("atac","ac","z"),"_D")
    zone <- filter(steps,group==arm) %>% arrange(desc(y))
    wt_labels <- c(wt_labels,signed(sel$value[match(name,sel$field)]), signed(zone$estimate[c(1,3)]))
    for (id in c("c","m")) {
        pair <- filter(bars, group==arm,code==id) %>% arrange(match(stage,c("P12","adult")))
        entry <- pair$panel[1]
        geom <- paths(both,paste0("//g[@id='",entry,"']/path"))
        stopifnot(length(geom)==3L)
        # Each layer is drawn twice, young before adult. Collect the right edge.
        for (k in 1:3) {
            field <- c("T_end","M_end","H_end")[k]
            ends <- numbers(unlist(regmatches(geom[k],gregexpr("H[0-9]+[.][0-9]+V",geom[k]))))
            positions[[paste(entry,field)]] <- coords(entry,field,pair$stage,pair[[field]],ends,7.6)
        }
        wt_labels <- c(wt_labels,sprintf("%.2f%%",c(pair$M[2],pair$H[2],pair$T)))
    }
}
# Each dot shares the numerical axis of its two whiskers. For the Ac
# series, the path starts ten units to the left of the diamond's center.
ordered <- steps %>% arrange(match(group,c("KR","Ac")),desc(y))
whisk <- paths(detail,"//g[@class='whisk']/path")
edges <- t(vapply(whisk,function(x) numbers(x)[1:2],numeric(2)))
key <- paste(ordered$group,ordered$zone)
dot <- as.numeric(xml_attr(xml_find_all(detail,"//g[@fill='#286698']/circle"),"cx"))
diamond <- paths(detail,"//path[@fill='#963d6a']")
dot <- c(dot,numbers(diamond[grepl("ZM",diamond,fixed=TRUE)])+10)
positions$means <- coords("detailed","effect",key,ordered$x,dot,33)
positions$lo <- coords("detailed","low",key,ordered$x1,edges[,1],33)
positions$hi <- coords("detailed","high",key,ordered$x2,edges[,2],33)
lines <- lines %>% arrange(condition,match(stage,c("P12","adult")))
age_path <- paths(detail,"//g[@id='age-comparison']/path[@fill='none']")
positions$cohorts <- coords("detailed","age labels",paste(lines$condition,lines$stage),
                           lines$y,numbers(age_path),-7.5)
points <- bind_rows(positions)
print(filter(points,!within_print_precision))
write_precise(points,"verification/external/96mc05_coordinates.tsv")

adult <- filter(changes, term=="adult", mark!="untyped") %>%
    arrange(match(mark,c("M","H","T","F")),match(side,c("high","low")))
long_values <- chem$mean[match(c("M","H","T"),chem$metric)]
main <- c(signed(regions$correlation[regions$method=="spearman"],3L),same,"12.5",
          signed(ordered$estimate),sprintf("%.2f%%",lines$pct[c(1,3,4,2)]),signed(adult$points))
labels <- bind_rows(check_strings("WT and KO",both,c(wt_labels,"12.5")),
                    check_strings("detailed",detail,main),
                    check_strings("working",overview,signed(c(ordered$estimate[c(1,4)],long_values))))
write_precise(labels,"verification/external/96mc05_labels.tsv")
print(filter(labels,!agree))
stopifnot(all(labels$agree))
cat(nrow(labels),"decimal labels,",nrow(points),"drawing coordinates,",sum(!points$within_print_precision),
    "coordinate differences above the printing bound\n")
