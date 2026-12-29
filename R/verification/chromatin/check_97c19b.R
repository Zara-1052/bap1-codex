source("verification/chromatin/discussion/check_display.R")

root <- "../investigations/polycomb/results"
old <- function(name) read_source(file.path(root,name))
response <- fresh("flank_effects")
read_effects <- function(kind,definition) {
  x <- old(paste0("side_",kind,"_inference.tsv.gz"))
  a <- x[mode==definition & driver=="k36me2" & model=="local" & frac==.25 & measure=="ratio" &
        where %in% c("inner","near","outer") & (scope=="complete" | (scope=="within_gene" & region==where))]
  rbind(a[,.(mode,scope,stage="P12",region,where,pairs=p12_n,delta=early,low=early_low,high=early_high)],
        a[,.(mode,scope,stage="adult",region,where,pairs=adult_n,delta=adult,low=adult_low,high=adult_high)])
}
y <- rbind(read_effects("plot","plot"),read_effects("raw","map30"))
# Use 29s23's 2e-10 bounds for four-pair contrasts and limits.
compare_tables("97c19b_flanks",response,y,c("mode","scope","stage","region","where"),
      c("delta","low","high"),atol=2e-10,thresholds=list(delta=0,low=0,high=0))
x <- fresh("age_components")
terms <- melt(x,id.vars=c("population","region","age","contributing"),
         variable.name="metric",value.name="estimate",variable.factor=FALSE)
z <- old("side_contribution_effects.tsv")[scope=="complete" & region==where & zero=="carry" &
   metric %in% c("within","amount","total"),.(population="summit flanks",region,age,contributing=loci,metric,estimate)]
g <- old("within_contribution_initial_summary.tsv")[mode=="map30" & driver=="k36" & area=="internal" &
      match=="sequence" & baseline=="none" & subset=="all" & zero=="carry" & metric %in% c("within","amount","total"),
      .(population="gene interiors",region="25kb",age=outcome,contributing=genes,metric,estimate)]
compare_tables("97c19b_components",terms,rbind(z,g),c("population","region","age","metric"),
       "estimate",atol=2e-10,thresholds=list(estimate=0))
stopifnot(all(fresh("locality")$most_negative),all(response[region==where & stage=="adult",delta]<0))
stopifnot(grepl("same stretch",passage("K73"),fixed=TRUE),grepl("different loci",passage("K82"),fixed=TRUE))
print(x[age=="adult_minus_early"])
cat("K82 amount estimates are confined to flank and within-gene definitions. No center decomposition was reported.\n")

