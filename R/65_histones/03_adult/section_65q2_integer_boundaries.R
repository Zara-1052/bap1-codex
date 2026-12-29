# 65_histones/03_adult/section_65q2_integer_boundaries.R
# Does the stated “at least 20%” include a fall from five fragments to four?
# Unit    One peak with an observed reduction in the maximum, by cutoff.
# Inputs  65q full-autosome and three-library peak tables.
# Outputs 65_histones/03_adult/tables/{boundary_effects,mapq_by_run}.tsv
#         and quality_changes.tsv.gz.
# From research/R in mariner_env run
# Rscript 65_histones/03_adult/section_65q2_integer_boundaries.R

source("shared/precision.R")
out <- "65_histones/03_adult/tables"
peaks <- read.delim(file.path(out,"autosome_peaks.tsv.gz"))
lower <- read.delim(file.path(out,"lower_cutoffs.tsv.gz"))

# 1. A floating-point subtraction can turn an exact fifth into a
# value slightly below .2. Compare integers by cross-multiplication.
# There is no measured share at a zero maximum. Exclude that case.
cat(sprintf("1 - 4/5 = %.17g. Numeric comparison %s, exact comparison %s\n",
            1-4/5,1-4/5>=.2,100*(5-4)>=20*5))
membership <- function(d,cutoff,percent,scope) {
  high <- d[[paste0("q",cutoff)]]
  old_share <- if (scope=="all") d$share else 1-high/pmax(d$all,1L)
  historical <- old_share>=percent/100
  exact <- d$all>0 & 100*(d$all-high)>=percent*d$all
  boundary <- d$all>0 & 100*(d$all-high)==percent*d$all
  gap <- abs(d$c5-d$all)-abs(d$c5-high)
  tags <- data.frame(scope,cutoff,percent,mark=d$mark[1],sid=d$sid[1],run=d$run[1])
  tags$group <- if (startsWith(d$sid[1],"P60") && d$mark[1] %in% c("H3K27ac","H3K27me3"))
     "2025-04-01" else "other"
  metrics <- function(use) {
    data.frame(n=sum(use),closer_all=sum(use & gap<0),closer_cut=sum(use & gap>0),tied=sum(use & gap==0),
       median_c5_over_all=median(d$c5[use]/d$all[use]),
       median_c5_over_cut=median(d$c5[use]/pmax(high[use],1L)))
  }
  old <- metrics(historical)
  revised <- metrics(exact)
  names(old) <- paste0("historical_",names(old))
  names(revised) <- paste0("corrected_",names(revised))
  summary <- cbind(tags,old,revised,at_boundary=sum(boundary),no_maximum=sum(d$all==0L),
      gained=sum(exact & !historical),lost=sum(historical & !exact))
  changed <- which(historical!=exact)
  ids <- d[changed,c("chrom","line","rs","re","c5","all")]
  detail <- data.frame(ids,filtered=high[changed],fraction=old_share[changed],
                       historical=historical[changed],corrected=exact[changed],gap=gap[changed])
  list(summary=summary,changes=cbind(tags[rep(1L,length(changed)),],detail))
}

# 2. The two source scripts differed on zero total coverage. Keep
# their cases separate even when they repeat a Q30 comparison.
panels <- list()
for (d in split(peaks,peaks$run)) {
  for (p in c(10L,20L,30L)) panels[[length(panels)+1L]] <- membership(d,30L,p,"all")
}
for (d in split(lower,lower$run)) {
  for (q in c(1L,2L,10L,30L)) panels[[length(panels)+1L]] <- membership(d,q,20L,"focused")
}
effects <- do.call(rbind,lapply(panels,"[[","summary"))
changes <- do.call(rbind,lapply(panels,"[[","changes"))
write_precise(effects,file.path(out,"boundary_effects.tsv"))
write_precise(changes,file.path(out,"quality_changes.tsv.gz"))

# 3. Compare the exceptional April collection and the remaining runs.
# These are counts of peak-file observations. The same locus could
# occur in several files. Ties remain in the denominator.
columns <- c("historical_n","historical_closer_all","historical_closer_cut","historical_tied",
             "corrected_n","corrected_closer_all","corrected_closer_cut","corrected_tied","gained","lost")
summary <- aggregate(effects[columns],effects[c("scope","group","cutoff","percent")],sum)
print(subset(summary,percent==20))
print(aggregate(effects[effects$scope=="focused",columns],
                effects[effects$scope=="focused","cutoff",drop=FALSE],sum))
write_precise(summary,file.path(out,"mapq_by_run.tsv"))
cat("Saved",nrow(changes),"changed memberships with measured heights in",out,"\n")
