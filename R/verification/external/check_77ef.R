# Rscript verification/external/check_77ef.R
# Check every plotted point, assay, position and label and compare
# both cross-check populations to the original. Preserve the 2e-11
# point effect tolerance. Recheck the two source tolerances in 77f.
source("verification/core/compare.R")
source("shared/precision.R")
old <- "../investigations/tet_reference/results"
tables <- "77_matched_histories/tables"
data.table::setDTthreads(1L)
ans <- list()
x <- read_tsv(file.path(old,"history_primary_effects.tsv"))
groups <- c("pc_early","frank_early","gc_early")
d <- subset(x,mode=="r1" & mark=="h" & other %in% groups)
main <- subset(d,source %in% c("pc_vs_mean","lab"))
main$position <- match(main$other,groups)-1L
main$text_x <- main$hi+.26
plot <- read.delim(file.path(tables,"history_plot.tsv"),colClasses=c(annotation="character"))
stopifnot(all(plot$annotation==sprintf("%+.2f",plot$difference)),nrow(plot)==6L)
num <- c("spatial_late","spatial_other","difference","lo","hi",paste0("pair",0:3),"pool_lo","pool_hi","text_x")
ans$figure <- compare_tables(plot[names(main)],main,"history figure",c("source","other"),num,2e-11)
initial <- subset(d,source %in% c("pc_vs_WT1","pc_vs_WT2"))
points <- data.frame(source="pc_vs_mean",other=initial$other,point=initial$source,observed=initial$difference,
                     y=match(initial$other,groups)-1L+.24)
for (j in 0:3) {
  lab <- subset(d,source=="lab")
  points <- rbind(points,data.frame(source="lab",other=lab$other,point=paste0("pair",j),observed=lab[[paste0("pair",j)]],
                                    y=match(lab$other,groups)-1L+.17+.065*j))
}
ans$points <- compare_tables(file.path(tables,"history_points.tsv"),points,"history controls",
                              c("source","other","point"),"observed",2e-11)
stopifnot(min(points$observed)> -5,max(points$observed)<6.7,min(main$lo)> -5,max(main$hi)<6.7)
joint <- read_tsv(file.path(tables,"joint_check.tsv"))
quality <- read_tsv(file.path(tables,"quality_check.tsv"))
stopifnot(nrow(joint)==432L,nrow(quality)==414L)
a <- subset(read_tsv(file.path(old,"history_balance.tsv.gz")),term=="difference"&correction=="none"&window=="spatial")
a$source <- paste0("pc_vs_",a$control)
keys <- c("mode","late","other","source","mark")
ref <- merge(a,x,by=keys)
ans$joint <- compare_tables(joint[c(keys,"value","difference")],ref[c(keys,"value","difference")],
                           "common history",keys,c("value","difference"),2e-11)
q <- subset(read_tsv(file.path(old,"quality_support.tsv.gz")),weight=="region"&selection=="retained"&
                                  signal %in% c("q20_h","q20_m","q20_s"))
q$term <- sub("q20","raw",q$signal)
s <- read_tsv(file.path(old,"same_regions_both.tsv.gz"))
s$window[s$window=="gene"] <- "body"
s$support[s$support=="matched6"] <- "six"
keys <- c("mode","support","group","window","term")
ref <- merge(q,s,by=keys,suffixes=c("_rescan","_first"))
vars <- c("estimate_rescan","estimate_first")
ans$quality <- compare_tables(quality[c(keys,vars)],ref[c(keys,vars)],"common quality",keys,vars,2e-11)
save_comparison(do.call(rbind,ans),"verification/external/77ef.tsv")
