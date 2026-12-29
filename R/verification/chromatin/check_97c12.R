source("verification/chromatin/discussion/check_display.R")

orig <- "../investigations/polycomb/results/raw_adult_site_map30.tsv.gz"
x <- read_source(file.path(tables,"peak_evidence.tsv.gz"))
y <- fread(orig)[primary==TRUE]
fields <- c("landmark","chrom","center","ctrl_total","mut_total","below")
a <- x[,..fields]
b <- y[,..fields]
a[,c("gain","new_site","tested"):=list(x$more,x$new,x$fitted)]
b[,c("gain","new_site","tested"):=list(y$gain,y$new_site,is.finite(y$FDR))]
compare_tables("97c12_membership",a,b,"landmark")
# The source used eight significant digits for individual effects.
compare_printed("97c12_numbers",x[,.(landmark,logFC,PValue,FDR=q)],y[,.(landmark,logFC,PValue,FDR)],
    "landmark","%.8g")
src <- "../investigations/prc2_panel/results"
g <- fresh("pilot_gate")[version=="reported"]
l <- fresh("pilot_libraries")[version=="reported"]
z <- read_source(file.path(src,"enrichment.tsv"))
fields <- c("library","antibody","genotype","me3_only","bivalent")
compare_tables("97c12_pilot",l[,..fields],z[,..fields],"library",c("me3_only","bivalent"),
  atol=1e-12,thresholds=list(me3_only=2,bivalent=2))
r <- fread(file.path(src,"gate.tsv"))
compare_tables("97c12_gate",g[,names(r),with=FALSE],r,"antibody",c("min_ctrl_me3_only","min_ctrl_bivalent"),atol=1e-12)
g <- g[preparation==260522]
stopifnot(all(g$controls==2),!any(g$pass),sum(l[preparation==260522,!is.na(control_check)])==8)
t <- fresh("peak_tally")
p <- "peak_tally.tsv"
note <- "All 16 tracks excluded. Four antibody decisions used both controls, totaling eight control tracks."
cells <- list(
 claim("A24","eligible gain summits","4,752",sum(t$summits),-1,p,"sites"),
 claim("A24","count model gain","1,897",t[more==TRUE,sum(summits)],-1,p,"sites",
       "4,670 fitted among 4,752. BH denominator 9,132 of the larger active population."),
 claim("A24","new called peak at summit","54",t[new==TRUE,sum(summits)],-1,p,"sites",
       "53 of 54 also passed the count test."),
 claim("A24","eligible pilot tracks","0 of 16",sum(g$retained),-1,"pilot_gate.tsv","tracks",note,target=0),
 claim("A24","pilot track population","16 tracks",sum(g$tracks),-1,"pilot_gate.tsv","tracks",note,target=16),
 claim("K60","active H2AK119ub-gain summits","4,752",nrow(x),-1,"peak_evidence.tsv.gz","sites"))
save_checks("97c12",do.call(rbind,cells))

