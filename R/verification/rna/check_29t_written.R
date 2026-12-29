# Rscript verification/rna/check_29t_written.R
# Audit the regional transfer, site, long-gene, granule, matched-depth
# and conditional estimates in investigations/polycomb/takei.md.
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("verification/rna/printed_claims.R")
folder <- "29_takei/tables/transfer"
read_transfer <- function(k) fread(file.path(folder,paste0("takei_",k)),na.strings="NA")
records <- list()
record <- function(place,x,text,exact=FALSE) {
  records[[length(records)+1L]] <<- printed_claim(place,x,text,exact)
}

# Signal agreement at 200 kb, 29t10–13
available <- fread(file.path(folder,"regional_eligibility.tsv"))
record("autosomal regions",available[,c(.N,sum(complete),sum(eligible),sum(analysis),
       sum(analysis & clean_tiles==200L))],"11836 11606 11305 10873 8477",TRUE)
a <- read_transfer("associations.tsv.gz")[profile=="median"]
rho <- function(mark,field,text) record(paste(mark,field),
       a[source==paste0("Granule_",mark) & target==field,rho],text)
rho("H3K27ac","ac_c","0.713")
rho("H3K27me3","me3_c","0.393")
rho("RNAPIISer5-P","rna_c","0.577")
rho("H3K36me3","k36me3_c","0.660")
rho("H3K36me3","P21_k36tri","0.571")
rho("H3K36me2","k36me2_c","-0.089")
rho("H3K36me2","P21_k36","-0.075")
r <- read_transfer("reference_agreement.tsv")
agreement <- function(channel,stage,assay,reference,text) {
  record(paste(channel,stage,assay,reference),r[mark==channel & age==stage &
     source==assay & comparison==reference,rho],text)
}
agreement("H3K27me3","P21","IP","Granule_IF","0.315")
agreement("H3K27me3","P21","adjusted","Granule_IF","-0.019")
agreement("H3K27me3","P21","input","Granule_IF","0.583")
agreement("H3K27me3","P21","IP","lab_control","0.829")
agreement("H3K27ac","P21","IP","Granule_IF","-0.090")
agreement("H3K27ac","P21","IP_top","Granule_IF","0.250")
agreement("H3K27ac","P21","IP","Zhao_P20","0.327")
agreement("H3K27ac","P21","IP_top","Zhao_P20","0.650")
agreement("H3K27ac","P20","Zhao","Granule_IF","0.616")
agreement("H3K27ac","P20","Zhao","lab_control","0.851")
agreement("H3K27ac","P7","IP","Granule_IF","0.620")
cov <- read_transfer("covariance.tsv")[cell=="Granule" & profile=="median"]
association <- function(mark1,mark2,text) record(paste(mark1,mark2),
   cov[(x==mark1 & y==mark2)|(x==mark2 & y==mark1),rho],text)
association("H3K27me2","H3K27me3","0.821")
association("H3K27me2","H3K27ac","0.632")
association("H4K20me3","SF3A66","0.814")
association("H4K20me3","LaminB1","-0.883")

# Representative summits, 29t14
e <- fread(file.path(folder,"site_enrollment_median.tsv"))
record("site eligibility",e[,c(.N,sum(eligible),sum(representative),sum(relative_new),
       sum(eligible & relative_new),sum(representative & relative_new))],"4752 4541 2476 54 52 27",TRUE)
rates <- read_transfer("sites_median_rates.tsv")[exposure=="Granule_H3K27me2"]
events <- function(group,outcome,counts,values) {
  x <- rates[subset==group & endpoint==outcome]
  record(paste(group,outcome,"events"),c(x$events_case,x$n_case,x$events_other,x$n_other),counts,TRUE)
  record(paste(group,outcome,"ratio"),c(rr=x$rr,lo=x$rr_lo,hi=x$rr_hi),values)
}
events("single","relative_new","8 619 8 619","1.00 0.44 2.21")
events("single","cross","9 619 20 619","0.45 0.23 0.88")
events("single","GT1","38 619 104 619","0.37 0.25 0.51")
events("all","relative_new","10 1105 18 1075","0.54 0.25 0.92")
site_effect <- function(kind,adjustment,text) {
  x <- read_transfer(paste0("sites_",kind,"_effects.tsv"))[population=="single" & mode=="map30" &
           predictor=="Granule_H3K27me2" & rule==adjustment]
  values <- c(estimate=x$adult,low=x$adult_low,high=x$adult_high,chr_low=x$adult_chr_low,chr_high=x$adult_chr_high)
  record(paste(kind,adjustment,"adult me3"),head(values,length(strsplit(text," ")[[1L]])),text)
}
site_effect("median","unweighted","-0.303 -0.413 -0.194")
site_effect("median","local","-0.177 -0.326 -0.028 -0.361 0.0002")
site_effect("fraction","unweighted","-0.168 -0.284 -0.052")
site_effect("fraction","local","-0.157 -0.224 -0.091")
site_effect("fraction","spatial","-0.073 -0.148 0.003 -0.350 0.186")
record("local mean plotted me3",read_transfer("sites_median_support.tsv")[population=="single" &
       predictor=="Granule_H3K27me2" & rule=="local",me3_d],"-0.007")

# Projection and long genes, 29t15
support <- read_transfer("gene_median_support.tsv")[location=="body"]
record("K36 gene counts",support[panel=="K36_high",c(n_assigned,eligible)],"701 698",TRUE)
record("K36 retained percent",support[panel=="K36_high",100*c(upper_weight,lower_weight)],"99.9 99.1")
record("lab100 membership",support[panel=="lab100_primary",c(eligible,upper_n,lower_n)],"98 65 33",TRUE)
gene <- function(mode,group,mark,text) {
  d <- read_transfer(paste0("gene_",mode,"_effects.tsv.gz"))
  z <- d[panel==group & location=="body" & marker==paste0("Granule_",mark)]
  record(paste(mode,group,mark),c(delta=z$effect,low=z$chr_low,high=z$chr_high),text)
}
gene("median","K36_high","pol_vs_speckle","0.017 -0.062 0.090")
gene("median","K36_high","H3K27me2","0.072 -0.085 0.229")
gene("median","K36_high","H3K27me3","0.020 -0.117 0.173")
gene("median","lab100_primary","pol_vs_speckle","-0.011 -0.142 0.158")
gene("median","lab100_primary","LaminB1","0.326 0.066 0.593")
gene("median","lab100_external","LaminB1","-0.093 -0.470 0.325")
gene("fraction","lab100_primary","LaminB1","0.328 0.060 0.627")
gene("fraction","lab100_external","LaminB1","-0.090 -0.489 0.380")

# Prediction, 29t16
m <- read_transfer("median_models.tsv.gz")[first=="Granule_all"]
f <- read_transfer("fraction_models.tsv.gz")[first=="Granule_all"]
age <- m[target=="me3_d" & second=="baseline"]
predict_row <- function(baseline_name,text) {
  z <- age[adjust==baseline_name & population=="regional"]
  y <- age[adjust==baseline_name & population=="single"]
  record(paste("median prediction",baseline_name),c(baseline=z$baseline,after=z$q2,
     delta=z$delta,low=z$low,high=z$high,single=y$delta,single_low=y$low,single_high=y$high),text)
}
predict_row("minimal","0.063 0.167 0.104 0.077 0.125 0.038 0.023 0.051")
predict_row("context","0.285 0.302 0.018 0.006 0.030 0.006 -0.006 0.017")
predict_row("normal","0.406 0.413 0.007 0.003 0.014 0.005 -0.006 0.014")
predict_row("joint","0.636 0.659 0.022 0.015 0.033 -0.001 -0.006 0.004")
record("five held chromosomes",age[adjust=="joint" & population!="sites",held_delta],"0.043 -0.005")
record("fraction regional",f[target=="me3_d" & population=="regional" & second=="baseline" & adjust=="joint",
               c(delta,low,high)],"0.027 0.019 0.039")
record("fraction single",f[target=="me3_d" & population=="single" & second=="baseline" & adjust=="joint",
               c(delta,low,high)],"0.002 -0.002 0.007")
k36 <- function(base,term,text) record(paste("regional K36",base,term),
       m[target=="k36me2_d" & population=="regional" & adjust==base & second==term,c(delta,low,high)],text)
k36("context","baseline","0.054 0.037 0.074")
k36("context","without_H3K27me3","0.025 0.010 0.042")
k36("context","without_H3K9me3","0.010 0.004 0.016")
k36("joint","baseline","0.011 0.003 0.017")

# Granule groups, 29t17
gr <- read_transfer("granule_prediction.tsv")[summary=="median" & adjust=="context"]
record("shared regions",unique(read_transfer("granule_coverage.tsv")$shared_bins),"10871",TRUE)
record("granule K36 prediction",gr[target=="k36me2_d",range(delta)],"0.044 0.049")
record("granule me3 prediction",gr[target=="me3_d",range(delta)],"0.014 0.019")
by_group <- read_transfer("granule_k36.tsv")[summary=="median"]
record("granule sites",by_group[1L,c(n_sites,n_bins)],"4539 2475",TRUE)
record("granule weight",by_group[1L,100*c(retained_upper,retained_lower)],"95.2 94.5")
record("first profile K27me2",by_group[rep==1L & leiden==0L & marker=="H3K27me2",c(delta,chr_low,chr_high)],
       "0.215 0.121 0.310")
difference <- read_transfer("granule_k36_differences.tsv")[summary=="median" & marker=="H3K27me2"]
record("first animal second minus first",difference[1L,c(cluster_1_minus_0,chr_low,chr_high)],"-0.002 -0.092 0.093")
record("second animal second minus first",difference[2L,c(cluster_1_minus_0,chr_low,chr_high)],"0.006 -0.033 0.048")
profile_range <- function(label,text) record(paste("granule",label),by_group[marker==label,range(delta)],text)
profile_range("H3K27me2","0.213 0.223")
profile_range("H3K27ac","0.174 0.213")
profile_range("RNAPIISer5-P","0.186 0.197")
profile_range("H4K20me3","0.239 0.332")
profile_range("LaminB1","-0.216 -0.203")

# Two assignment mice, 29t18–19
j <- read_transfer("paircheck_effects.tsv")[source=="assigned" & scale=="ratio"]
paired <- function(marker,text) {
  x <- j[selection==marker]
  together <- x[rule=="average"]
  record(paste("pair",marker),c(first=x[rule=="one",adult],second=x[rule=="two",adult],
    combined=together$adult,low=together$adult_low,high=together$adult_high,chr_low=together$adult_chr_low,
    chr_high=together$adult_chr_high),text)
}
paired("intensity","-0.271 -0.009 -0.137 -0.308 0.034 -0.487 0.192")
paired("frequency","-0.081 -0.110 -0.094 -0.208 0.019 -0.230 0.041")
paired("without_K27me3","-0.092 -0.033 -0.063 -0.161 0.035 -0.186 0.082")
paired("both_marks","0.176 -0.256 -0.045 -0.060 -0.030 -0.186 0.111")
chosen <- read_transfer("stratified_support.tsv")[rule=="conditional"]
record("dual channel ties",chosen[selection=="both_marks" & assign_rep==1,c(n_high,n_low)],"622 620",TRUE)
record("me2-only checked",chosen[selection=="without_K27me3",100*checked],"2.38 3.30")
hits <- read_transfer("stratified_rates.tsv")[selection=="without_K27me3" & endpoint=="relative_new" & rule=="conditional"]
record("first events",hits[1L,c(events_case,n_case,events_alt,n_alt)],"6 620 8 620",TRUE)
record("second events",hits[2L,c(events_case,n_case,events_alt,n_alt)],"8 620 5 620",TRUE)
record("first event difference",hits[1L,100*c(difference,chr_low,chr_high)],"-0.87 -2.08 0.20")
record("second event difference",hits[2L,100*c(difference,chr_low,chr_high)],"-0.13 -1.10 0.62")
pair <- j[selection=="both_marks" & rule=="two_minus_one"]
record("two minus one",pair[,c(adult,adult_low,adult_high,adult_chr_low,adult_chr_high,min_leave,max_leave)],
        "-0.432 -0.587 -0.276 -0.815 -0.127 -0.467 -0.357")
record("weight overlap",pair[,100*c(mass_upper,mass_lower)],"24 25")

# Sampling depth, 29t20
z <- read_transfer("depth_summary.tsv")
draw <- read_transfer("depth_sampled_cells.tsv.gz")
setnames(draw,"repeat","iteration")
totals <- draw[,.(n=.N,spots=sum(spots)),by=.(contrast,iteration)]
record("number of pairs",c(unique(totals[contrast=="Bergmann",n]),unique(totals[contrast=="Purkinje",n])),
      "483 128",TRUE)
record("Bergmann spots",totals[contrast=="Bergmann",range(spots)/1e6],"3.25 3.35")
record("Purkinje spots",totals[contrast=="Purkinje",range(spots)/1e6],"0.82 0.90")
record("matched regions",c(unique(z[other=="Bergmann",n]),unique(z[other=="Purkinje",n])),"10873 10867",TRUE)
depth <- function(y,cell,text) {
  selected <- z[adjust=="context" & target==y & other==cell]
  record(paste("depth",y,cell),c(full=selected$full,balanced=selected$balanced,low=selected$low,high=selected$high),text)
}
depth("k36me2_d","Bergmann","0.070 0.047 0.034 0.062")
depth("k36me2_d","Purkinje","0.083 0.040 0.024 0.057")
depth("me3_d","Bergmann","0.027 0.018 0.004 0.033")
depth("me3_d","Purkinje","0.028 0.010 0.001 0.020")
record("matched reduction",z[adjust=="context" & target=="k36me2_d" & other=="Purkinje",
          c(-difference,-diff_high,-diff_low,min_draw,max_draw)],"0.043 0.035 0.052 0.036 0.046")
record("matched joint",z[adjust=="joint" & target=="k36me2_d" & other=="Purkinje",c(balanced,low,high)],
       "0.007 0.003 0.010")
record("matched normal",z[adjust=="normal" & target=="me3_d" & other=="Purkinje",c(-balanced,-high,-low)],
       "0.008 0.001 0.016")
save_claims(records,"verification/rna/29t_written.tsv")
