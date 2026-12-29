source("verification/chromatin/discussion/check_display.R")

root <- "../investigations/polycomb/results"
old <- function(name) read_source(file.path(root,name))
readouts <- fresh("response_libraries")[version=="expression",
    .(mark,endpoint,track,upper,lower,log2contrast)]
y <- old("k36_all_readouts.tsv")[mode=="expression" & window %in% c("local","held"),names(readouts),with=FALSE]
# Use 29k14 and 19's 2e-8 + 2e-10 relative propagated overlap-fit tolerance.
compare_tables("97c20_libraries",readouts,y,c("mark","endpoint","track"),
    c("upper","lower","log2contrast"),atol=2e-8,rtol=2e-10,thresholds=list(log2contrast=0))
early <- old("k36_all_library.tsv")[mode=="expression" & metric %in% c("local","held"),
    .(version="expression",mark,endpoint,pairs,estimate,lower,upper)]
late <- old("six_outcomes.tsv.gz")[scope=="all" & contrast %in% c("k36me2_balanced","k36me3_balanced") &
     outcome %in% c("me3_local","rna_held"),.(version="six_balanced",mark=sub("_balanced","",contrast),
        endpoint=ifelse(outcome=="rna_held","nuclear_RNA","H3K27me3"),pairs,estimate,lower,upper)]
fits <- fresh("response_estimates")
compare_tables("97c20_tests",fits,rbind(early,late),c("version","mark","endpoint"),
   c("estimate","lower","upper"),atol=2e-8,rtol=2e-10,thresholds=list(estimate=0,lower=0,upper=0))
bins <- read_source(file.path(tables,"response_bins.tsv.gz"))
control <- readRDS("29_polycomb/tables/connected/rna_by_site.rds")
ids <- match(bins$landmark,control$landmark)
columns <- grep("^RNAseq",names(bins),value=TRUE)
stopifnot(!anyNA(ids),all(bins$center>=bins$start),all(bins$center<bins$end),
          setequal(control$held,c(3,5,6,7)))
compare_tables("97c20_bins",bins[,c("landmark",columns),with=FALSE],
    data.table(landmark=control$landmark[ids],control$broad[ids,columns]),"landmark",columns,atol=1e-13)
print(fits)
p <- "response_estimates.tsv"
a <- fits[version=="expression" & mark=="k36me2"]
cells <- list(
 claim("K98","H3K27me3","−0.85",a[endpoint=="H3K27me3",estimate],2,p,
       explanation="Expression adjustment using five H3K36me2 pairs. The age analysis uses six and different covariates."),
 claim("K99","RNA bin width","25 kb",unique(bins$end-bins$start)/1000,-1,"response_bins.tsv.gz","kb",
       "3,943 fixed bins contain 4,752 summits. A single bin can carry several summit weights.",target=25),
 claim("K99","held nuclear RNA","−0.241",a[endpoint=="nuclear_RNA",estimate],3,p,"log2 CPM"))
save_checks("97c20",do.call(rbind,cells))

