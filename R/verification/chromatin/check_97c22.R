source("verification/chromatin/discussion/check_display.R")

# Cross-check repeated method descriptions against the recorded settings.
# The archived script is quoted text only. No lab script is executed.
study <- "../reviews/opus_audit/parmar_method"
printed <- readLines(file.path(study,"results/parmar_fulltext_extracted.txt"),warn=FALSE)
trace <- readLines(file.path(study,"logs/lab_code_checks.log"),warn=FALSE)
stopifnot(grepl("identified local maxima",printed[303],fixed=TRUE),
          grepl("99 th percentile",printed[303],fixed=TRUE),
          grepl("S1 Fig",printed[342],fixed=TRUE))
for (text in c("(C) Strategy for normalizing","(D) Normalized","(E) Normalized H2AK119ub",
         "(F) Coverage tracks","(G) Scatter plot comparison")) {
    if (!grepl(text,printed[344],fixed=TRUE)) stop("Missing S1 legend ",text)
}
formula <- trace[grep("^(132:z|136:nf)",trace)]
stopifnot(identical(gsub(" ","",sub("^[0-9]+:","",formula)),
                    gsub(" ","",normalization[38:39])))
q <- as.numeric(sub(".*quantile[(]x,([.][0-9]+)[)].*","\\1",formula[1]))
stopifnot(grepl("score / nf[s],2",trace[grep("^170:.*nf",trace)[1]],fixed=TRUE))
p <- fresh("percentile_libraries")
may <- p[plain_RPKM==TRUE]
stopifnot(nrow(may)==4,unique(may$date)=="2025-05-14",all(p$zeros>0),
         min(may[genotype=="mut",p99_input])>max(may[genotype=="ctrl",p99_input]),
         max(may[genotype=="mut",multiplier])<min(may[genotype=="ctrl",multiplier]))
b <- "percentile_libraries.tsv"
tail <- fresh("percentile_tail")[peak_start=="as_read"]
print(range(tail$tail_percent))
stopifnot(all(tail$tail_percent>=100*(1-q)))
cohort <- read_source("29_parmar_method/tables/libraries.tsv")
compare_tables("97c22_roster",p[,.(lib,date,srr,genotype)],cohort[,.(lib,date,srr,genotype)],"lib")
decision <- read_source(file.path(tables,"regional_decisions.tsv.gz"))
reported_q <- as.numeric(sub(".*< ([0-9.]+),.*","\\1",passage("N162")))
stopifnot(all((decision$decision %in% c("down","up","tie"))==
           (is.finite(decision$adjusted) & decision$adjusted<reported_q)))
qualified <- decision[decision %in% c("down","up")]
print(qualified[,.(min_abs=min(abs(displayed)),calls=.N),by=.(panel,scale)])
stopifnot(max(qualified[,min(abs(displayed)),by=.(panel,scale)]$V1)<log2(1.5))
attenuation <- fresh("attenuation")
print(attenuation)
s <- fresh("state_support")
state_id <- function(id) as.integer(sub("S","",s$id[s$id==id]))
local <- read_source("28_specificity/tables/local/peaks_me3.tsv.gz")
radius <- unique(as.integer(sub(".*local","",grep("^localq_bins_local[0-9]+$",names(local),value=TRUE))))
stopifnot(250L %in% radius)
cells <- list(
 claim("N31","normalization percentile","99th",q*100,-1,b,"percentile",target=99),
 claim("N33","quantile after masking","99th",q*100,-1,b,"percentile",target=99),
 claim("N38","source quantile",".99",q,-1,b,"probability"),
 claim("N39","index of reference library","1",which(p$lib=="Ctrl1"),-1,b,"index"),
 claim("N46","plain inputs on May 14","four",nrow(may),-1,b,"libraries",target=4),
 claim("N57","mutant p99s above both controls","Both",sum(may[genotype=="mut",p99_input]>
   max(may[genotype=="ctrl",p99_input])),-1,b,"libraries",target=2),
 claim("N89","nominal upper tail","1%",round(100*(1-q),12),-1,"percentile_tail.tsv","percent",
       "Including ties gives 1.002 to 1.119 percent of retained bins."),
 claim("N132","ChromHMM identifier","3",state_id("S3"),-1,"state_support.tsv","state"),
 claim("N149","regional control roster","six",sum(cohort$genotype=="ctrl"),-1,b,"libraries",target=6),
 claim("N149","regional mutant roster","six",sum(cohort$genotype=="mut"),-1,b,"libraries",target=6),
 claim("N162","regional thresholds","0.05",reported_q,-1,"regional_decisions.tsv.gz","adjusted p",
       "Checked against every nonmissing test, including calls below 1.5-fold."),
 claim("N247","normalization percentile","99th",100*q,-1,b,"percentile",target=99),
 claim("N354","local comparison radius","250 kb",radius[radius==250L],-1,"domain_support.tsv.gz","kb",target=250),
 claim("S20","normalization percentile","99th",100*q,-1,b,"percentile",target=99),
 claim("S20n2","normalization percentile","99th",100*q,-1,b,"percentile",target=99),
 claim("S20n3","bivalent state","state 3",state_id("S3"),-1,"state_support.tsv","state",target=3),
 claim("S20n3","active enhancer state","State 12",state_id("S12"),-1,"state_support.tsv","state",target=12))
save_checks("97c22",do.call(rbind,cells))

