source("verification/chromatin/discussion/check_display.R")

src <- "../reviews/opus_audit/atac_counts"
v <- read_source(file.path(src,"verify/results/v13_de_asrun.tsv"))[regions=="all"]
x <- fresh("atac_units")[version=="reported"]
for (label in c("reads","frags")) {
  observed <- x[,.(libsize,N=rows,sig=get(label),up=get(paste0(label,"_up")),down=get(paste0(label,"_down")))]
  compare_tables(paste0("97c17b_",label),observed,v[counts==label,names(observed),with=FALSE],"libsize")
}
reported <- read_source(file.path(src,"results/runs.tsv"))
reported[,run:=ifelse(startsWith(table,"fullpeak_txt"),"full",ifelse(startsWith(table,"summit_xlsx"),"summit","other"))]
fields <- c("run","rows","sig","up","down")
compare_tables("97c17b_reports",fresh("atac_reports")[,..fields],reported[run!="other",..fields],"run")
gr <- fresh("atac_graphics")
old <- read_source(file.path(src,"results/artifact_crosswalk.tsv"))[endsWith(artifact,".gz"),
    .(artifact,rows,from_summit=in_summit_run_up+in_summit_run_down,
      from_appended=in_fullpeak_run_summit_up+in_fullpeak_run_summit_down)]
compare_tables("97c17b_heatmaps",gr[endsWith(artifact,".gz"),names(old),with=FALSE],old,"artifact")
stopifnot(all(gr[!endsWith(artifact,".gz"),summit_match & !full_match]))
observed <- fresh("atac_changes")
print(observed)
summary <- observed[,.(min_fewer=min(fewer_with_fragments),max_fewer=max(fewer_with_fragments),
     min_more=min(more_with_reads),max_more=max(more_with_reads)),by=version]
print(summary)
p <- "atac_changes.tsv"
notes <- "The slide divides by read calls and the source by fragment calls. Historical bounds round alike. Correcting the BED start shifts the lower decrease to 5.45%."
cells <- list(
 claim("A28","fewest percent removed","6–8%",summary[version=="reported",min_fewer],0,p,"percent",notes,target=6),
 claim("A28","most percent removed","6–8%",summary[version=="reported",max_fewer],0,p,"percent",notes,target=8))
save_checks("97c17b",do.call(rbind,cells))
