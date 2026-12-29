# Rscript verification/external/check_87u1416.R
# Inspect the plotted positions captured directly from three original
# Matplotlib versions. Verify every coordinate before axis clipping.
source("verification/external/limit_compare.R")
folder <- file.path(limit_root,"figures")
display <- function(name) read_tsv(file.path(folder,paste0(name,".tsv")))
ref <- display("reference")
adult <- display("adult")
classes <- display("classes")
fifths <- display("fifths")
means <- display("figure_deciles")
split <- display("split_curves")
checks <- list()
point <- function(panel,x,y,bottom,top,kind="line")
  data.frame(panel,kind,x=as.vector(x),y=as.vector(y),bottom,top)
controls <- adult[adult$genotype=="ctrl",]
mutants <- adult[adult$genotype=="mut",]
a <- ref[order(ref$group,ref$day),]
b <- adult[order(adult$genotype,adult$date,adult$sample),]
d <- fifths[order(fifths$date,fifths$rank),]
crows <- do.call(rbind,lapply(c("high","low"),function(g) {
  x <- classes[classes$group==g,]
  x <- x[order(x$mark),]
  point("C",rep(x$x,3),c(x$delta,x$lo,x$hi),-.82,.64)
}))
compare_positions <- function(new,old,source) {
  old$panel <- substr(old$panel,1,1)
  compare_tables(new,old,source,numeric_fields=c("x","y"),atol=2e-13)
}
for (version in c("first","second","final")) {
  old <- file.path(releases,version)
  first <- version=="first"
  z <- rbind(
    point("A",if (first) a$first_x else a$day,a$relative,.65,1.35),
    point("B",c(-.28,.28,.72,1.28,0,1),rep(c(controls$average[1],mutants$average[1],adult$maximum[1]),each=2),-.035,.6),
    point("B",b$x,b$observed,-.035,.6,"marker"),
    crows,point("C",0:1,c(0,0),-.82,.64),
    point("D",c(1:5,0,1),c(d$average[1:5],0,0),-.21,.5),
    point("D",d$x,d$effect,-.21,.5,"marker"))
  checks[[paste0(version,"_history")]] <- compare_positions(z,read_tsv(file.path(old,"history.tsv")),paste(version,"history"))
  lines <- list()
  for (p in c("frank","lineage")) for (mark in c("ac","ub")) {
    tag <- c(frank_ac="A",frank_ub="B",lineage_ac="C",lineage_ub="D")[[paste(p,mark,sep="_")]]
    bounds <- if (p=="frank") {if (first) c(-.72,.59) else c(-.84,.62)} else if (first) c(-.48,.52) else c(-.50,.65)
    for (age in c("P12","adult")) {
      y <- split[split$panel==p & split$mark==mark & split$age==age,]
      y <- y[order(y$ac_hold,y$bin),]
      m <- means[means$panel==p & means$mark==mark & means$age==age,]
      lines[[length(lines)+1L]] <- point(tag,c(y$bin,m$bin),c(y$shift_centered,m$mean_shift),bounds[1],bounds[2])
    }
    lines[[length(lines)+1L]] <- point(tag,0:1,c(0,0),bounds[1],bounds[2])
  }
  checks[[paste0(version,"_deciles")]] <- compare_positions(do.call(rbind,lines),
                          read_tsv(file.path(old,"curves.tsv")),paste(version,"curves"))
}
checks$display <- compare_tables(means,file.path(review,"results/figure_deciles.tsv"),"means",
                  c("panel","mark","age","zone","bin"),"mean_shift",atol=5.01e-12)
clips <- display("clipping")
stopifnot(sum(clips$clipped_first)==1L,!any(clips$clipped_final),
          clips$bin[clips$clipped_first]==10L,clips$age[clips$clipped_first]=="adult")
for (fig in c("history","curves")) {
  pdf <- file.path(folder,paste0(fig,".pdf"))
  stopifnot(file.info(pdf)$size>10000,any(grepl("Pages: +1$",system2("pdfinfo",pdf,stdout=TRUE))))
}
cat("Checked 58 history and 288 decile coordinates in each of three versions\n")
save_comparison(do.call(rbind,checks),"verification/external/87u1416.tsv")
