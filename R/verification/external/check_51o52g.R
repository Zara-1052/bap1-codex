# Rscript verification/external/check_51o52g.R
# Reconstruct both original plot transformations from the reference
# tables. Include axes and data ordering, all bar lengths and every
# confidence limit. For counts and group positions use exact checks.
# Use 1e-8 absolute and 1e-9 relative for the scores from 51c and the
# printed differences that feed these graphics.
source("verification/core/compare.R")
source("shared/precision.R")
ref <- "../investigations/dyads/results"
read <- function(name) read_tsv(file.path(ref,name))
starting <- readRDS("51_dyads/tables/starting_levels.rds")
products <- readRDS("52_neighbors/tables/same_cpg.rds")
checks <- list()
x <- subset(read("distance_summary.tsv.gz"),panel=="atac_loss" & mode=="locus" & mask=="wide" &
             hi<=2000 & !band %in% c("core","flank"))
x <- x[order(x$lo),]
y <- do.call(rbind,lapply(c("M","H","S"),function(k) data.frame(x[c("band","lo","hi","n","n_sites")],
                 x=(x$lo+x$hi)/2,mark=k,delta=x[[k]],lower=x[[paste0(k,"_lo")]],upper=x[[paste0(k,"_hi")]])))
stopifnot(min(y$n)==3003,max(y$n)==3622,all(y$lower>= -4.5 & y$upper<=16.2))
checks$profile <- compare_tables(starting$profile,y,"distance",numeric_fields=c("lower","delta","upper"),atol=1e-8)
x <- subset(read("baseline_summary.tsv"),panel=="atac_loss" & weighting=="locus")
x$index <- match(x$low,sort(unique(x$low)))
x$total <- ave(x$weight,x$window,FUN=sum)
x$percent <- 100*x$weight/x$total
x$bar_x <- x$index+ifelse(x$window=="core",-.185,.185)
x$point_x <- x$index+ifelse(x$window=="core",-.055,.055)
keep <- c("window","low","high","occurrences","weight","H","H_lo","H_hi","percent","total","bar_x","point_x")
checks$baseline <- compare_tables(starting$baseline[keep],x[keep],"baseline",c("window","low"),
                                  c("weight","H","H_lo","H_hi","percent","total"),atol=1e-8)
x <- subset(read("matched_splits.tsv.gz"),panel=="atac_loss" & metric=="H" & minimum==10 & rule %in% c("raw","S1"))
x$index <- match(paste(x$rule,x$distribution),c("raw overlap","S1 overlap","S1 core","S1 flank"))
z <- do.call(rbind,lapply(c("core","flank"),function(w) data.frame(x[c("index","test_pair")],
    window=w,effect=x[[w]],at=x$index+ifelse(w=="core",-.17,.17))))
z$point <- z$at+rep(seq(-.081,.081,length.out=4)[match(z$test_pair,sort(unique(z$test_pair)))],1)
z$average <- ave(z$effect,z$index,z$window,FUN=mean)
p <- merge(starting$distribution,starting$bars[c("index","window","mean")],by=c("index","window"))
p$average <- p$mean
checks$observed <- compare_tables(p[names(z)],z,"matching",c("index","test_pair","window"),
                                 c("effect","average"),atol=1e-8)
x <- subset(read("rank_summary.tsv"),sort=="M" & window %in% c("core","body") &
                         panel %in% c("genes","ub_gain","frank_Late","atac_loss"))
x$group <- match(x$panel,c("genes","ub_gain","frank_Late","atac_loss"))
z <- do.call(rbind,lapply(c("within_H","H"),function(k) data.frame(x[c("panel","group","n","train_batch")],
        measurement=k,value=x[[k]],x=x$group+ifelse(k=="within_H",-.145,.145))))
z$point <- z$x+ifelse(z$train_batch==1,-.054,.054)
z$delta <- ave(z$value,z$panel,z$measurement,FUN=mean)
y <- merge(products$ranks,products$means[c("panel","measurement","delta")],by=c("panel","measurement"))
checks$quarters <- compare_tables(y[names(z)],z,"quarters",c("panel","measurement","train_batch"),
                                  c("delta","value"),atol=1e-8)
x <- subset(read_tsv("../investigations/counts/results/site_results.tsv"),support=="min2" &
           panel %in% unique(y$panel) & window %in% c("core","body") & metric %in% c("shared","corrected","cross"))
x$group <- match(x$panel,c("genes","ub_gain","frank_Late","atac_loss"))
x$x <- x$group+.25*(match(x$metric,c("shared","corrected","cross"))-2)
checks$corrected <- compare_tables(products$tests,x,"integer_counts",c("panel","metric"),
            c("value","lo","hi","omit_min","omit_max"),atol=1e-8,rtol=1e-9)
scale <- read("scale_plot.tsv")
checks$scale <- compare_tables("52_neighbors/tables/scale_plot.tsv",scale,"scale_lengths",
        numeric_fields=names(scale)[-1],atol=1e-8,rtol=1e-8)
for (k in names(scale)[-1]) {
  v <- products$segments[products$segments$metric==k,]
  stopifnot(all(v$scale==scale$scale),max(abs(v$right-cumsum(scale[[k]])))<=1e-6,
       all((v$percent>=8)==(scale[[k]]>=8)),all(round(v$percent)==round(scale[[k]])))
}
x <- subset(read("nearby_splits.tsv.gz"),rule=="near200" & window=="flank" & metric=="adult_S" &
                       startsWith(pair,"batch") & panel!="frank_Early")
x$x <- match(x$panel,c("atac_loss","ac_loss","ub_gain","frank_Late","atac_gain","ring_gain"))+
       ifelse(x$pair=="batch1",-.105,.105)
checks$neighbors <- compare_tables(products$neighbors,x,"nearby",c("panel","pair"),
          c("distance","high","low","value","lo","hi","omit_min","omit_max"),1e-8,1e-9)
save_comparison(do.call(rbind,checks),"verification/external/51o52g.tsv")
