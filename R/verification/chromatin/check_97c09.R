source("verification/chromatin/discussion/check_display.R")

src <- "../reviews/synthesis_contacts"
get_original <- function(name) read_source(file.path(src,"results",paste0(name,".tsv")))
grid <- as.data.table(readRDS("39_contact_reviews/tables/grid.rds"))
g <- fread(file.path(src,"data/grid.tsv.gz"))
fields <- c("chrom","start","end","valid","hub","ordinary","early_hub")
compare_tables("97c09_grid",grid[,..fields],g[,..fields],c("chrom","start"))
measure <- fresh("strong_libraries")
stopifnot(max(abs(measure$value-measure$scaled),na.rm=TRUE)<1e-13)
old <- get_original("marks_by_library")[mask=="complete" &
    ((assay=="ub" & reference=="adult") | (assay=="pc1" & stage=="adult" & reference=="adult") |
     (assay=="me3" & stage=="adult"))]
# The two means and differences involve 430 and 8,179 windows.
# Allow 1e-12 absolute for summation order and the small OLS fits.
compare_tables("97c09_marks",measure[,!"scaled"],old[,!"mask"],"track",
               c("top","other","value"),atol=1e-12)
dates <- fresh("strong_dates")
compare_tables("97c09_dates",dates,get_original("ub_by_date"),c("stage","batch"),
               c("ctrl","mut","contrast"),atol=1e-12,thresholds=list(contrast=0))
changes <- fresh("strong_changes")
keys <- c("stage","reference","assay","quantity")
old <- get_original("marks")[mask=="complete"][changes,on=keys]
fields <- setdiff(names(changes),"pct")
compare_tables("97c09_effects",changes[,..fields],old[,..fields],keys,c("delta","lo","hi"),
               atol=1e-12,thresholds=list(delta=0,lo=0,hi=0))
a <- changes[assay=="ub" & stage=="P12"]
b <- changes[assay=="ub" & stage=="adult"]
m <- changes[assay=="me3"]
pc <- changes[assay=="pc1"]
p <- "strong_changes.tsv"
labs <- fresh("strong_support")
notes <- "Defined among windows passing common Hi-C coverage and mask criteria, prior to testing any selected pair."
cells <- list(
 claim("N301","strong windows","430",labs[adult=="strong",sum(windows)],-1,"strong_support.tsv","bins",notes),
 claim("N301","comparison windows","8,179",labs[adult=="comparison",sum(windows)],-1,"strong_support.tsv","bins",notes),
 claim("N307","P12 enrichment change","−13.5%",a$pct,1,p,"percent"),
 claim("N307","adult enrichment change","−15.2%",b$pct,1,p,"percent"),
 claim("N311","early histone day","12",as.integer(sub("P","",a$stage)),-1,p,"day"),
 claim("N313","P12 H2AK119ub","−0.210",a$delta,3,p),
 claim("N313","P12 lower","−0.323",a$lo,3,p),
 claim("N313","P12 upper","−0.097",a$hi,3,p),
 claim("N313","adult H2AK119ub","−0.238",b$delta,3,p),
 claim("N313","adult lower","−0.316",b$lo,3,p),
 claim("N313","adult upper","−0.160",b$hi,3,p),
 claim("N313","P12 collection dates decreasing","both",dates[stage=="P12",sum(contrast<0)],-1,"strong_dates.tsv","dates",target=2),
 claim("N313","adult collection dates decreasing","four",dates[stage=="adult",sum(contrast<0)],-1,"strong_dates.tsv","dates",target=4),
 claim("N417","PC1 strong","+0.119",pc[quantity=="top",delta],3,p,"PC1"),
 claim("N417","PC1 comparison","+0.123",pc[quantity=="other",delta],3,p,"PC1"),
 claim("N427","age selected","12",as.integer(sub("P","",m$reference)),-1,p,"day"),
 claim("N427","adult H3K27me3","+0.006",m$delta,3,p),
 claim("N427","adult H3K27me3 lower","−0.244",m$lo,3,p),
 claim("N427","adult H3K27me3 upper","+0.255",m$hi,3,p))
save_checks("97c09",do.call(rbind,cells))

