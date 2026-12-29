# Rscript verification/external/check_96gd05.R
# Read each signed entry in the original discussion in its own column.
# Treat a printed percentage as a level and a signed difference as points.
# First round only after the original expected quantity has been recovered.
suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
root <- "96_gene_development/tables"
age <- read.delim(file.path(root,"age_changes.tsv"))
effects <- read.delim(file.path(root,"genotype_changes.tsv"))
chromatin <- read.delim(file.path(root,"chromatin.tsv"))
notes <- readLines("../discussion/5hmc-k27ac.md",warn=FALSE)
age_row <- function(side,mark,condition="control") {
    d <- age[age$condition==condition & age$side==side & age$mark==mark,]
    stopifnot(nrow(d)==1)
    unlist(d[c("P12","adult","adult_minus_P12")])
}
model <- function(side,mark) {
    d <- effects[effects$side==side & effects$mark==mark,]
    setNames(d$points,d$term)[c("P12","adult","interaction")]
}
limits <- function(side,mark) {
    d <- effects[effects$side==side & effects$mark==mark & effects$term=="interaction",]
    unlist(d[c("points","lo","hi")])
}
# The label fields themselves include digits in 5mC and 5hmC. Discard
# only that first field, and retain both interval bounds and their sign.
check <- function(line,expected) {
    fields <- strsplit(notes[line],"|",fixed=TRUE)[[1]]
    values <- paste(fields[-(1:2)],collapse=" ")
    values <- chartr("−","-",values)
    tokens <- regmatches(values,gregexpr("[+-]?[0-9]+[.][0-9]+",values))[[1]]
    if (length(tokens)!=length(expected)) stop("Check note line ",line)
    text <- sprintf("%.2f",expected)
    data.frame(line, label=trimws(fields[2]), order=seq_along(tokens), source=tokens,
               measured=unname(expected), rounded=text, equal=as.numeric(tokens)==as.numeric(text),
               row.names=NULL)
}
marks <- c("T","M","H","F")
both <- function(fun,...) unlist(lapply(c("low","high"),fun,...),use.names=FALSE)
checks <- list()
for (i in seq_along(marks)) {
    mark <- marks[i]
    checks[[length(checks)+1L]] <- rbind(
        check(108+i,both(age_row,mark,"control")),
        check(143+i,both(age_row,mark,"mutant")),
        check(215+i,model("high",mark)),
        check(224+i,model("low",mark)),
        check(251+i,both(limits,mark)),
        check(450+i,both(function(s) age_row(s,mark)["adult"])))
}
for (i in seq_along(c("M","H","T","F"))) {
    mark <- c("M","H","T","F")[i]
    checks[[length(checks)+1L]] <- check(270+i,both(function(s) model(s,mark)["adult"]))
}
for (side in c("low","high")) {
    start <- if (side=="high") 167 else 175
    checks[[side]] <- rbind(check(start,age_row(side,"M")),
                    check(start+1,age_row(side,"M","mutant")),check(start+2,model(side,"M")))
}
checks$additional <- rbind(
    check(240,both(function(s) model(s,"M")["interaction"])),
    check(241,both(function(s) -model(s,"H")["interaction"])),
    check(242,both(function(s) model(s,"T")["interaction"])),
    check(614,both(function(s) age_row(s,"F")["adult_minus_P12"])),
    check(615,both(function(s) age_row(s,"M")["adult_minus_P12"])),
    check(616,both(function(s) model(s,"M")["adult"])),
    check(617,both(function(s) model(s,"M")["interaction"])))
for (i in 1:3) {
    key <- c("d_adult_ub","d_adult_ac","d_adult_atac")[i]
    checks[[length(checks)+1L]] <- check(499+i,chromatin$high_minus_low[chromatin$mark==key])
}
comparison <- bind_rows(checks) %>% arrange(line,order)
write_precise(comparison,"verification/external/96gd05.tsv")
print(filter(comparison,!equal))
cat(nrow(comparison),"printed results on",n_distinct(comparison$line),"source lines\n")
stopifnot(all(comparison$equal))

# Three contextual approximations use all 25 kb windows rather than the
# top fifth. Show the error in percentage points and both rounding orders.
grid <- read.delim("47_progression/tables/projection.tsv.gz") %>%
    filter(panel=="grid", centered, method=="disjoint",predictor=="D",response=="a",
           metric %in% c("share","mc","total")) %>%
    mutate(note_line=c(621,623,625)[match(metric,c("share","mc","total"))],
           approximate=as.numeric(sub(".*approximately ([0-9]+)%.*","\\1",notes[note_line])),
           measured_pct=projected_power*100, difference=approximate-measured_pct,
           direct=round(measured_pct), via_one_decimal=floor(round(measured_pct,1)+.5)) %>%
    select(note_line,metric,n,slope,approximate,measured_pct,difference,direct,via_one_decimal)
print(grid)
write_precise(grid,"verification/external/96gd05_context.tsv")
stopifnot(all(grid$slope<0),nrow(grid)==3,all(grepl("87,611",notes[621])),grepl("87,779",notes[623]),
          grid$n[grid$metric=="share"]==87611L,grid$n[grid$metric=="mc"]==87779L)
