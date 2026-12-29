# Rscript verification/contacts/check_92i.R
source("verification/contacts/compare.R")
d <- "92_provenance/tables/influence"
root <- "../reviews/opus_audit/provenance/verify/logs"
readings <- readLines(file.path(root,"v6_quiet_share_by_library.log"))
readings <- grep("^H3K27me3",trimws(readings),value=TRUE)
old <- fread(text=paste(readings,collapse="\n"),header=FALSE,colClasses=list(character=2),
    col.names=c("name","date","readable","quiet_share","ctrl_adult_share",
                "log2_quiet_vs_genotype_mean","log2_domain_vs_genotype_mean"))
a <- fread(file.path(d,"library_shares.tsv"),colClasses=list(character="date"))
for (v in names(old)[4:7]) set(a,j=v,value=round(a[[v]],4))
checks <- list(check_columns(a,old,"library shares",keys="name"))
pairs <- fread(file.path(d,"all_pair_omissions.tsv"))[release=="pair_export"]
dates <- fread(file.path(d,"all_date_omissions.tsv"),colClasses=list(character="omitted"))
prior <- "../investigations/ub_composition"
P <- fread(file.path(prior,"other_assays/results/pair_table.tsv"))[assay=="H3K27me3_adult" & route=="pairs"]
S <- fread(file.path(prior,"results/me3_selection_check.tsv"),colClasses=list(character="date"))
# Direct archive-based checksum using subtraction from totals (new R
# section uses subset means). Exact signed effects and 1e-12 arithmetic.
for (v in unique(pairs$contrast)) {
    a <- pairs[contrast==v]
    x <- P[[v]]
    expected <- data.table(omitted=P$unit,value=x,full=mean(x),excluding=(sum(x)-x)/(length(x)-1L),
             n_negative=sum(x<0)-as.integer(x<0))
    checks[[v]] <- check_columns(a,expected,paste(v,"omitted"),keys="omitted",
                        tolerance=1e-12,exact=c("value","n_negative"))
}
by_date <- S[,.(omitted=date,value=domain_minus_quiet,full=mean(domain_minus_quiet),
        excluding=(sum(domain_minus_quiet)-domain_minus_quiet)/(.N-1L)),by=set]
checks$date <- check_columns(dates,by_date,"date alternatives",keys=c("set","omitted"),tolerance=1e-12)
# Match each reported primary, omitted and range value at printed precision.
logs <- readLines(file.path(root,"v4_me3_loo.log"))
getnums <- function(x) as.numeric(regmatches(x,gregexpr("[-+]?[0-9]+[.][0-9]+",x))[[1]])
ids <- grep(": per pair",logs)
refs <- rbindlist(lapply(ids,function(i) {
    m <- getnums(logs[i+1])
    limits <- tail(getnums(logs[i+2]),2)
    data.table(contrast=sub(":.*","",logs[i]),full=m[1],excluding=m[2],percent_change=m[3],
               minimum=limits[1],maximum=limits[2])
}))
printable <- function(x) x[,.(full=round(full,4),excluding=round(excluding,4),percent_change=round(percent_change,1),
                               minimum=round(minimum,4),maximum=round(maximum,4)),by=contrast]
checks$log <- check_columns(printable(pairs[omitted=="2024-07-25_p2"]),refs,"printed pair values",keys="contrast")
ids <- grep(": dates ",logs)
refs <- rbindlist(lapply(ids,function(i) {
    m <- tail(getnums(logs[i]),5)
    data.table(contrast=sub(":.*","",trimws(logs[i])),full=m[1],excluding=m[2],percent_change=m[3],
               minimum=m[4],maximum=m[5])
}))
checks$dates <- check_columns(printable(dates[omitted=="2024-07-25"][,contrast:=set]),refs,
                             "printed date values",keys="contrast")
write_comparisons(checks,"92i.tsv")
