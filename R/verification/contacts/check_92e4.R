# Rscript verification/contacts/check_92e4.R
source("verification/contacts/compare.R")
out <- "92_provenance/tables/compartment"
root <- "../reviews/opus_audit/upstream"
study <- "../investigations/ub_composition"
checks <- list()
read <- function(path) {
    char <- intersect(c("date","unit"),names(fread(path,nrows=0L)))
    fread(path,na.strings=c("","NA"),colClasses=if (length(char)) list(character=char) else NULL)
}
new <- function(f) read(file.path(out,f))
u <- function(f) read(file.path(root,"results",f))
v <- function(f) read(file.path(root,"verify/results",f))
for (rule in c("cre","blacklist")) {
    a <- function(f) new(paste0(rule,"_class_",f,".tsv"))
    path <- function(f) file.path(root,"results",paste0("cre_",f,"_H2AK119ubLate",
                      if (rule=="blacklist") "_blacklists" else "",".tsv"))
    checks[[paste0(rule,"_class")]] <- check_columns(a("counts"),read(path("counts")),
                     paste(rule,"class and overlay"),keys="public_name")
    regions <- read(path("region_counts"))
    regions[,ordinal:=seq_len(.N),by=public_name]
    checks[[paste0(rule,"_regions")]] <- check_columns(a("regions"),regions,paste(rule,"all interval losses"),
        keys=c("public_name","ordinal"),tolerance=1e-15,exact=setdiff(names(regions),"frac_of_readable_total"))
    raw <- fread(path("territory"),header=FALSE,col.names=c("measure","bases"))
    checks[[paste0(rule,"_territory")]] <- check_columns(a("territory"),raw,paste(rule,"all territory"),
                    keys="measure")
    checks[[paste0(rule,"_effect")]] <- check_columns(a("effects"),read(path("date_effects")),paste(rule,"dates"),
                    keys=c("version","date"),tolerance=1e-12)
}
checks$territory <- check_columns(new("independent_territory.tsv"),v("cre_territory.tsv"),"verifier area",keys="region")
checks$counts <- check_columns(new("independent_counts.tsv"),v("cre_counts.tsv"),"verifier separate mask",
                    keys=c("public_name","mode"))
dates <- new("independent_effects.tsv")
checks$dates <- check_columns(dates,v("cre_date_effects.tsv"),"verifier log shares",
                  keys=c("mode","date"),tolerance=1e-12)
means <- v("cre_mean_effects.tsv")
setnames(means,1L,"class")
checks$mean <- check_columns(new("independent_means.tsv"),means,"verifier mean over dates",keys="class",tolerance=1e-12)
# Rebuild both historical anchor comparisons, including the unmasked
# half-pair RING1B reference before the correction.
orig <- read("22_ubiquitin/tables/historical/date_effects.tsv")
orig <- orig[mark %in% c("H2AK119ubLate","ub")]
terms <- c("quiet_inter","quiet_genic","flank","ub_other","active","bivalent","me3_only","quiet")
checks$date <- check_columns(dates[mode=="withcre"],orig,"original adult class anchors",keys="date",fields=terms,tolerance=1e-12)
original <- read("22_ubiquitin/tables/historical/compartment/summary.tsv")
prior <- new("matched_summary.tsv")[version=="half"]
band_row <- function(x) x[mark %in% c("ub","ring1b") & age=="adult" & table %in% c("quiet_by_PC1q","quiet_by_dist"),
              .(table,mark,cell=ifelse(table=="quiet_by_PC1q",sprintf("%.1f",pcq),dist),mean)]
match_row <- function(x) x[mark %in% c("ub","ring1b") & age=="adult" & pc!="mid(q2)",
                             .(table=paste0("matched_",focal),mark,cell=pc,mean)]
a <- rbind(band_row(original),match_row(prior))
b <- rbind(band_row(new("cre_summary.tsv")[version=="with_cre"]),match_row(new("cre_matched.tsv")[version=="with_cre"]))
d <- merge(a,b,by=c("table","mark","cell"),suffixes=c("_historical","_recount"),all=TRUE)
d[,`:=`(archived=mean_historical,rerun_with_cre=mean_recount,abs_diff=abs(mean_recount-mean_historical))]
write_precise(d,"verification/contacts/92e4_anchors.tsv")
checks$anchor <- check_columns(d,u("o3_anchor.tsv"),"adult O3 unmasked anchors",
        keys=c("table","mark","cell"),tolerance=1e-11)
write_comparisons(checks,"92e4.tsv")
