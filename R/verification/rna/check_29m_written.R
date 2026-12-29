# Rscript verification/rna/check_29m_written.R
# Compare the numbers stated in investigations/polycomb/marker_context.md
# to the new tables independently of the earlier numerical comparisons.
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("verification/rna/printed_claims.R")
base <- "29_marker/tables"
read_table <- function(suffix) fread(file.path(base,paste0("marker_",suffix)),na.strings="NA")
regions <- read_table("recovered.tsv.gz")
rates <- read_table("checked_initial_rates.tsv")[first=="gain" & population=="all"]
means <- read_table("checked_initial_means.tsv")[first=="gain" & population=="all" & method=="raw" & other=="other"]
effect <- read_table("checked_initial_effects.tsv")[first=="gain" & population=="all" & method=="raw" &
                   other=="other" & mode=="map30" & scale=="ratio" & mark=="me1"]
coverage <- read_table("parts_initial_coverage.tsv")[first=="gain" & other=="other" & match=="position" & group=="mut"]
position <- read_table("parts_initial_effects.tsv")[first=="gain" & other=="other" & match=="position" &
                   group=="mut" & mode=="map30"]
support <- read_table("parts_initial_support.tsv")[first=="gain" & other=="other" & match=="position"]
membership <- read_table("mass_initial_membership.tsv")[gt=="mut"]
sites <- read_table("mass_initial_sites.tsv.gz")
contrast <- read_table("mass_initial_contrasts.tsv")[condition=="mut" & tail=="gain"]
records <- list()
record <- function(label,v,text,exact=FALSE) {
  records[[length(records)+1L]] <<- printed_claim(label,v,text,exact)
}
record("measured classes",c(total=nrow(regions),gain=sum(regions$up),loss=sum(regions$down),
       other=sum(regions$class=="other")),"19633 441 339 18853",TRUE)
record("median spans by class",regions[,median(as.numeric(gene_bp)),by=class][order(class),V1],
       "35380 68677 15258")
rate <- function(column,counts,estimate,method_name="raw",comparator="other") {
  x <- rates[measure==column & method==method_name & other==comparator]
  place <- paste(column,method_name,comparator)
  record(paste(place,"count"),c(first=x$events_first,n_first=x$n_first,other=x$events_other,n_other=x$n_other),
         counts,TRUE)
  percentages <- if (length(strsplit(estimate," ")[[1L]])==5L)
     c(pct_first=100*x$rate_first,pct_other=100*x$rate_other) else NULL
  record(place,c(percentages,rr=x$ratio,lo=x$ratio_low,hi=x$ratio_high),estimate)
}
rate("same_adult_mut_any","35 441 3149 18853","7.9 16.7 0.48 0.31 0.65")
rate("same_ac_mut_any","228 441 7674 18853","51.7 40.7 1.27 1.14 1.41")
rate("same_ub_mut_any","203 441 6639 18853","46.0 35.2 1.31 1.15 1.46")
rate("same_mut_none","136 441 7446 18853","30.8 39.5 0.78 0.64 0.92")
rate("same_mut_all_below_10pct","344 441 12453 18853","78.0 66.1 1.18 1.12 1.25")
for (label in c("adult","ac","ub")) {
  row <- means[field==paste0("same_",label,"_mut_fraction")]
  record(paste(label,"coverage points"),100*c(first=row$first_mean,other=row$other_mean,diff=row$diff,
       lo=row$chr_low,hi=row$chr_high),switch(label,adult="0.38 4.77 -4.39 -5.01 -3.91",
               ac="7.28 7.59 -0.31 -2.31 1.89",ub="6.08 8.87 -2.78 -4.40 -1.06"))
}
rate("same_ac_mut_any","227 440 7655 18808","51.6 53.7 0.96 0.87 1.07","context")
rate("same_ub_mut_any","202 440 6616 18808","45.7 49.1 0.93 0.82 1.04","context")
rate("same_adult_mut_any","35 440 3138 18808","7.9 22.7 0.35 0.23 0.47","context")
rate("same_mut_none","136 440 7433 18808","31.0 22.2 1.39 1.17 1.60","context")
rate("same_mut_none","136 441 29 339","3.61 2.39 5.91",comparator="loss")
record("peak archive by sheet and genotype",read_table("consensus_recovery.tsv")[chromosomes=="autosomes",exact],
       "15091 14978 19105 23009 32986 28071 27635 25740",TRUE)
rate("ub4_mut_any","196 441 6301 18853","1.33 1.16 1.50")
rate("ub_mut_any","199 441 6447 18853","1.32 1.16 1.48")
for (label in c("adult","ac")) {
  density <- means[field==paste0(label,"_mut_density")]
  ranked <- means[field==paste0(label,"_mut_rank")]
  record(paste(label,"mutant level and percentile"),c(first=density$first_mean,other=density$other_mean,
       first_rank=ranked$first_mean,other_rank=ranked$other_mean),
       if (label=="adult") "0.151 0.720 37.8 50.2" else "0.858 0.935 50.5 49.8")
}
rate("adult_mut_above75","22 441 4815 18853","0.20 0.10 0.29")
rate("adult_mut_below25","131 441 4745 18853","1.18 1.03 1.35")
rate("ac_mut_above75","73 441 4760 18853","0.66 0.51 0.83")
rate("ac_mut_below25","61 441 4832 18853","0.54 0.41 0.67")
for (gt in c("mut","ctrl"))
  record(paste("H3K27me1 direction",gt),effect[comparison==gt,c(estimate=estimate,lo=low,hi=high)],
         if (gt=="mut") "1.051 0.862 1.240" else "0.224 0.183 0.264")
record("transcript counts",read_table("parts_transcripts.tsv")$n_autosomal,"135182 43783",TRUE)
record("positional support",c(gain=sites[class=="gain",sum(eligible)],other=sites[class=="other",sum(eligible)],
       first=support$n_first,other=support$n_other),"370 12057 370 12014",TRUE)
record("effective sizes",c(first=support$ess_first,other=support$ess_other),"370 7104")
peak <- function(tag,part,counts,values) {
  x <- coverage[mark==tag & area==part]
  record(paste(tag,part,"counts"),c(first=x$first_hits,other=x$other_hits),counts,TRUE)
  record(paste(tag,part,"weighted"),c(pct_first=100*x$first_rate,pct_other=100*x$other_rate,
       rr=x$rr,lo=x$rr_lo,hi=x$rr_hi),values)
}
peak("adult","promoter","31 2010","8.4 18.7 0.45 0.28 0.63")
peak("adult","interior","16 1495","4.3 13.9 0.31 0.18 0.43")
peak("ac","promoter","180 5376","48.6 53.5 0.91 0.81 1.01")
peak("ac","interior","41 2185","11.0 26.3 0.42 0.28 0.56")
peak("ub","promoter","169 4405","45.7 43.9 1.04 0.94 1.14")
peak("ub","interior","97 2982","26.1 31.9 0.82 0.70 0.96")
record("whole-region mutant H3K27ac among eligible gains",coverage[mark=="ac" & area=="whole",first_hits],"183",TRUE)
density <- function(tag,part,reported) {
  x <- position[mark==tag & area==part]
  v <- c(estimate=x$estimate,lo=x$low,hi=x$high,chr_lo=x$chr_low,chr_hi=x$chr_high)
  record(paste(tag,part,"log2 density"),head(v,length(strsplit(reported," ")[[1L]])),reported)
}
density("ac","promoter","-0.534 -0.629 -0.439")
density("ac","interior","-1.044 -1.304 -0.783")
density("ac","interior_minus_promoter","-0.509 -0.753 -0.265 -0.752 -0.195")
density("adult","promoter","-1.375")
density("adult","interior","-1.619")
density("adult","interior_minus_promoter","-0.244 -0.503 0.016 -0.566 0.063")
density("k4","first_interior_over_promoter","-5.11 -5.41 -4.82")
density("k4","other_interior_over_promoter","-3.83 -4.02 -3.72")
density("k4","promoter","0.005 -0.087 0.098")
density("me1","first_interior_over_promoter","-0.174 -0.209 -0.138")
gain <- sites[class=="gain"]
record("missing interiors",c(omitted=sum(!gain$eligible),short=sum(gain$interior_bp<1000),
       none=sum(gain$interior_bp==0),other=sites[class=="other",sum(!eligible)]),"71 71 55 6796",TRUE)
record("gain region medians",c(omitted=median(gain[eligible==FALSE,gene_bp]),
       retained=median(gain[eligible==TRUE,gene_bp])),"4786 42741")
row <- membership[mark=="ac" & tail=="gain"]
record("H3K27ac omitted mass",c(omitted=row$omitted,retained=row$restricted,fraction=100*row$fraction_omitted,
       other=membership[mark=="ac" & tail=="other",omitted]),"2.646 0.515 49.7 1.231")
record("H3K27me3 omitted mass",membership[mark=="adult" & tail=="gain",c(omitted,restricted)],"0.151 0.151")
ratio <- function(tag,set,part,policy,reported) {
  x <- contrast[mark==tag & population==set & area==part & method==policy]
  record(paste(tag,set,part,policy),c(estimate=x$ratio,lo=x$lo,hi=x$hi),reported)
}
ratio("ac","missing","whole","density","1.10 0.64 1.44")
ratio("ac","missing","whole","capped","1.03 0.69 1.33")
record("visible interiors",contrast[mark=="ac" & area=="interior" & population=="less_hidden" &
       method=="density",c(n_first,n_other)],"314 9279",TRUE)
ratio("ac","less_hidden","interior","density","-0.85 -1.13 -0.47")
ratio("adult","less_hidden","interior","density","-1.97 -2.28 -1.67")
ratio("ac","eligible","interior","density","-0.71 -0.98 -0.34")
ratio("adult","eligible","interior","density","-1.87 -2.18 -1.56")
save_claims(records,"verification/rna/29m_written.tsv")
