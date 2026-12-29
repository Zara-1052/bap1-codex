source("verification/chromatin/discussion/check_display.R")

base <- "../reviews/opus_audit/parmar_method/results"
scales <- c("percentile (lab tracks)","depth (equal track total)")
actual <- as.data.table(read.delim(file.path(tables,"regional_decisions.tsv.gz"),check.names=FALSE))
summary <- fresh("regional_calls")
# Compare every key, adj. p, effect, untested row, direction and crossing.
# 29pm10 already refit each limma model. Its numerical allowance for
# model arithmetic is stricter than required for these printed cells.
for (set in c("me3late","pcgenes")) {
  source <- read_source(file.path(base,paste0(set,"_region_results.tsv.gz")))
  old <- source[scale %in% scales,.(region,scale=ifelse(scale==scales[1],"percentile","equal_total"),
       n_zero,displayed=FC_ratio_of_means,coefficient=limma_logFC,p=P.Value,adjusted=adj.P.Val)]
  old[,decision:=fcase(is.na(adjusted),"untested",adjusted>=.05,"no call",displayed<0,"down",
                      displayed>0,"up",default="tie")]
  compare_tables(paste0("97c06_",set),actual[panel==set,names(old),with=FALSE],old,
                 c("region","scale"),c("displayed","coefficient","p","adjusted"),
                 1e-10,thresholds=list(displayed=0,adjusted=.05))
  prior <- read_source(file.path(base,paste0(set,"_call_summary.tsv")))
  prev <- prior[scale %in% scales,.(scale=ifelse(scale==scales[1],"percentile","equal_total"),
             down=down_adjP05,up=up_adjP05,median_log2FC=median_FC_ratio_of_means,tested=n_tested)]
  compare_tables(paste0("97c06_",set,"_summary"),summary[panel==set,names(prev),with=FALSE],
                 prev,"scale","median_log2FC",1e-12)
}
cases <- list()
for (i in 1:6) {
  where <- paste0("N",c(154:156,158:160)[i])
  column <- c("down","up","median_log2FC")[(i-1)%%3+1]
  study <- if(i<=3) "me3late" else "pcgenes"
  current <- summary[panel==study][match(c("percentile","equal_total"),scale)]
  tokens <- trimws(strsplit(passage(where),"|",fixed=TRUE)[[1]])
  for (j in 1:2) cases <- c(cases,list(
    claim(where,paste(study,current$scale[j],column),tokens[j+2L],current[[column]][j],
      if (column=="median_log2FC") 3 else -1,"regional_calls.tsv",
      if (column=="median_log2FC") "log2" else "intervals")))
}
center <- fresh("constant_offset")
stopifnot(max(center$max_centering_error)<1e-12,all(center$offset==-.276))
cases <- c(cases,list(claim("N398","illustrative offset magnitude","0.276",
              -unique(center$offset),3,"constant_offset.tsv")))
save_checks("97c06",do.call(rbind,cases))
print(fresh("attenuation")[,.(panel,fewer_down,percent_fewer,percent_smaller_median)])
