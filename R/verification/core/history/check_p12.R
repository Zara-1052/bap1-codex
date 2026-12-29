# Rscript verification/core/history/check_p12.R
# Exact changed sets, supported directions and totals. The earlier
# 08c diagnostic checks the individual statistics at full precision.
source("shared/precision.R")
folder <- "08_pool_models/historical"
impact <- read.delim(file.path(folder,"pseudocount_impact.tsv"))
switches <- read.delim(file.path(folder,"pseudocount_switches.tsv.gz"))
read_fit <- function(unit,tag) {
    f <- paste0("P12_",unit,tag,"_wald.tsv.gz")
    data.table::fread(file.path("../investigations/assay_model/results",f),
                      data.table=FALSE,na.strings="NA")
}
decision <- function(x) ifelse(x$ok & x$q_fixed<.05,sign(x$beta),0)
keys <- function(x) paste(x$mark,x$source_idx)
checks <- list()
for(unit in c("genes","peaks")){
    a <- read_fit(unit,"")
    b <- read_fit(unit,"_published")
    stopifnot(identical(keys(a),keys(b)),!anyDuplicated(keys(a)),all(a$delta==b$delta))
    before <- decision(a)
    after <- decision(b)
    reference <- a[before!=after,]
    found <- switches[switches$unit==unit,]
    stopifnot(setequal(keys(found),keys(reference)),!anyDuplicated(keys(found)))
    i <- match(keys(found),keys(a))
    stopifnot(all(before[i]==ifelse(found$raw_call,sign(found$beta_raw),0)),
              all(after[i]==ifelse(found$added_call,sign(found$beta_added),0)))
    for(mark in c("mc","hmc")){
        take <- a$mark==mark
        x <- impact[impact$unit==unit & impact$mark==mark,]
        record <- data.frame(unit,mark,n=sum(take),raw=sum(before[take]!=0),
            added=sum(after[take]!=0),missed=sum(!a$ok[take]),
            switched=sum(take & before!=after),reversed=sum(take & before*after<0),
            q_matches=sum((after[take]!=0)==(b$auto_q[take]<.05)))
        stopifnot(record$n==x$tested,record$raw==x$raw,record$added==x$added,
            record$missed==x$unestimable_raw,record$switched==x$lost+x$gained+x$reversed,
            record$reversed==x$reversed,record$q_matches==record$n)
        checks[[paste(unit,mark)]] <- record
    }
}
results <- do.call(rbind,checks)
print(results)
write_precise(results,"verification/core/history/p12_revisions.tsv")
