# Rscript verification/contacts/check_92q5.R
source("verification/contacts/compare.R")
d <- "92_provenance/tables/markers"
old <- "../reviews/opus_audit/provenance/verify/logs"
inputs <- fread(file.path(d,"cre_inputs.tsv"))
records <- fread(file.path(d,"cre_supplied.tsv"))
rules <- fread(file.path(d,"cre_score_rule.tsv"))
stopifnot(all(inputs$reference_md5=="dd4c79bb07eef33c91dbeb80b057a073"),
          all(rules[score>=100 & score<=310,numeric & !text]),nrow(records)==5L)
checks <- list()
for (spec in c("text","numeric")) {
    file <- if (spec=="text") "v5_cre_reads_attempt1_awk_string_bug_killed.log" else "v5_cre_reads.log"
    x <- grep("^H3K27me3",readLines(file.path(old,file)),value=TRUE)
    expected <- fread(text=paste0(paste(x,collapse="\n"),"\n"),header=FALSE,col.names=names(records)[2:8])
    checks[[spec]] <- check_columns(records[version==spec],expected,paste("logged",spec),keys="library")
}
log <- readLines(file.path(old,"v5_cre_positions.log"))
i <- grep("^==",log)
positions <- rbindlist(lapply(i,function(j) {
    pair <- strsplit(trimws(log[j+1L]),"[ :]+")[[1L]]
    data.table(library=sub(":.*","",sub("^== ","",log[j])),bin=as.integer(pair[seq(1L,length(pair),2L)]),
             n=as.integer(pair[seq(2L,length(pair),2L)]))
}))
write_precise(positions,"verification/contacts/92q5_positions.tsv")
sums <- positions[,.(n=sum(n)),by=library]
checks$counts <- check_columns(records[version=="numeric" & library %in% sums$library,
                      .(library,n=cre_mates_R1+cre_mates_R2)],sums,"observed aggregate position totals",keys="library")
write_comparisons(checks,"92q5.tsv")
