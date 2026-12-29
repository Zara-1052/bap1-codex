# Rscript verification/external/check_96mc07.R
# Check the four sets of illustrated notes against numeric cohort means.
# A signed two- or three-place estimate is matched at its published precision.
source("shared/precision.R")
d <- "96_matched_centers/tables"
fetch <- function(stem) read.delim(file.path(d,paste0(stem,".tsv")))
notes <- function(name) readLines(file.path("../discussion",name),warn=FALSE)
handout <- "methylation-model/README.md"
phenotype <- "methylation-phenotype.md"
guide <- "methylation-film/README.md"
talk <- "methylation-film-discussion.md"
reg <- fetch("regional_correlations")
levels <- fetch("levels")
arms <- c("KR","Ac")
x <- fetch("center_changes")
x <- x[match(arms,x$group),]
z <- fetch("center_and_flank")
outer <- subset(z,zone=="outer")
effects <- fetch("chromatin_by_group")
field <- function(stem) {
    y <- subset(effects,field==paste0("center1k_adult_",stem,"_D"))
    y$value[match(arms,y$group)]
}
# Rows with two named groups always list KR first.
groups <- list(ub=field("ub"),k27=field("k27"),ac=field("ac"),atac=field("atac"),
               M=x$M,H=x$H,CAC=x$CAC,T=x$T,outer=outer$estimate[match(arms,outer$group)])
check <- function(name,line,values) {
    cells <- strsplit(notes(name)[line],"|",fixed=TRUE)[[1]]
    s <- chartr("−","-",paste(cells[-(1:2)],collapse=" "))
    labels <- unlist(regmatches(s,gregexpr("[+-]?[0-9]+[.][0-9]+",s)))
    places <- nchar(sub(".*[.]","",labels))
    if (length(labels)!=length(values)) stop("Check ",name," line ",line)
    data.frame(name,line,field=trimws(cells[2]),position=seq_along(labels),estimate=values,
               displayed=labels,match=as.numeric(labels)==round(values,places))
}
checks <- list()
for (item in list(list(guide,32,c("ub","ac","M","H","CAC","T")),
                  list(phenotype,37,c("ub","M","H","T","outer")),
                  list(talk,54,c("ub","k27","ac","atac","M","H","CAC","T")),
                  list(handout,62,c("M","H","T","outer")))) {
    for (i in seq_along(item[[3]])) {
        checks[[length(checks)+1L]] <- check(item[[1]],item[[2]]+i-1,groups[[item[[3]][i]]])
    }
}
for (i in 1:2) {
    one <- levels[levels$group==arms[i],]
    order_rows <- match(c("P12 c","P12 m","adult c","adult m"),paste(one$stage,one$code))
    checks[[length(checks)+1L]] <- check(handout,23+i,c(one$T[order_rows],x$T[i]))
    age <- read.delim("96_gene_development/tables/age_changes.tsv")
    q <- subset(age,mark=="M" & side=="high" & condition==c("control","mutant")[i])
    checks[[length(checks)+1L]] <- check(phenotype,60+i,unlist(q[c("P12","adult","adult_minus_P12")]))
}
for (i in 1:3) checks[[length(checks)+1L]] <- check(phenotype,79+i,reg$correlation[2*i-c(1,0)])
result <- do.call(rbind,checks)
write_precise(result,"verification/external/96mc07.tsv")
print(table(result$name,result$match))
stopifnot(all(result$match))
# The width adjective belongs to the written notes. The displayed
# program says "windows". Preserve the wider rows and all support changes.
probe <- fetch("probe_width")
positive <- subset(probe,group=="up")
negative <- subset(probe,group=="down")
counts <- subset(positive,subset=="noncre")
strict <- subset(positive,subset=="exact401")
stopifnot(grepl("7,518 adult 401 bp windows",notes(guide)[22],fixed=TRUE))
stats <- read.delim("66_noncg/tables/GST401_sensitivity.tsv")
new <- subset(stats, outcome=="Fold" & subgroup=="clean" & model %in% c("new","new_CAC"))
stopifnot(nrow(new)==2L, all(new$n==196641))
show <- function(y) format(y,big.mark=",",trim=TRUE)
statement <- function(x) paste(show(x$n_increase),"of",show(x$n_with_sites))
stopifnot(grepl(statement(counts),notes(talk)[81],fixed=TRUE),
          grepl(statement(subset(positive,subset=="noCG")),notes(talk)[83],fixed=TRUE),
          grepl(with(subset(negative,subset=="noncre"),paste(show(n_decrease),"of",show(n_with_sites))),
                notes(talk)[82],fixed=TRUE),
          all(vapply(sprintf("%.3f",new$R2),function(v) grepl(v,notes(talk)[84],fixed=TRUE),logical(1))))
print(c(removed_gains=counts$n_input-strict$n_input,removed_positives=counts$n_increase-strict$n_increase,
        change_pp=strict$increase_pct-counts$increase_pct))
# The separate 25 kb note reports linear correlations on a smaller cohort.
line <- notes("cac.md")[14]
pearson <- subset(reg,method=="pearson")
annotations <- substring(sprintf("%.3f",pearson$correlation[c(1,2,4)]),2)
tail <- fetch("tail_means")
labels <- c(annotations,as.character(tail$n),sprintf("%.2f",abs(unlist(tail[c("F_M","F_H","F_T")]))))
stopifnot(all(vapply(labels,function(v) grepl(v,line,fixed=TRUE),logical(1))))
cat("CAC geography, direction and prediction statements checked\n")
