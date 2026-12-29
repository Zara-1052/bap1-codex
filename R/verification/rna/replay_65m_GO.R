# From research/R in mariner_env   Rscript verification/rna/replay_65m_GO.R
# Capture each original threshold family and query, including every ID
# of the 12 decile samples and the independent seed-7 sample.
origin <- "../reviews/opus_audit/meth_result4"
destination <- file.path(Sys.getenv("METH4_REPLAY","verification/rna/iterations/65_context"),"go")
stopifnot(dir.create(destination,recursive=TRUE,showWarnings=FALSE))
counter <- 0L
capture <- function(genes,universe,result) {
  counter <<- counter+1L
  columns <- c("ID","Description","GeneRatio","BgRatio","pvalue","p.adjust","qvalue")
  saveRDS(list(genes=genes,universe=universe,values=result[,columns]),
          file.path(destination,sprintf("enrichment_%02d.rds",counter)))
  cat("Captured",counter,"gene entries",length(genes),"terms",nrow(result),"\n")
}
for (which_file in c("code/go_check.R","verify/code/v6_go.R")) {
  script <- file.path(origin,which_file)
  code <- readLines(script)
  cat(script,digest::digest(file=script,algo="sha256"),"\n")
  code[startsWith(code,"here <-")] <- "here <- origin"
  code[startsWith(code,"OUT <-")] <- "OUT <- destination"
  code <- sub('write.table(top, file.path(res,','write.table(top, file.path(destination,',code,fixed=TRUE)
  code <- sub('write.table(summ, file.path(res,','write.table(summ, file.path(destination,',code,fixed=TRUE)
  code <- sub('  list(all=r, sig=sig)','  capture(genes,universe,r)\n  list(all=r, sig=sig)',code,fixed=TRUE)
  code <- sub('  as.data.frame(r)','  capture(unique(g),args$universe,r@result)\n  as.data.frame(r)',code,fixed=TRUE)
  code <- sub('  r <- run(pick, uni,','  saveRDS(pick,file.path(destination,paste0("draw_",k,".rds")))\n  r <- run(pick, uni,',code,fixed=TRUE)
  code <- sub('mD <- map(pick)','saveRDS(pick,file.path(destination,"draw_v6.rds"))\nmD <- map(pick)',code,fixed=TRUE)
  lines <- grep("write.table\\(",code,value=TRUE)
  stopifnot(all(grepl("file.path\\((destination|OUT),",lines)))
  print(lines)
  eval(parse(text=code))
  if (which_file=="code/go_check.R") {
    saveRDS(g,file.path(destination,"gene_lookup.rds"))
    stopifnot(counter==18L)
  }
}
stopifnot(counter==23L)
cat("Saved all 23 original fits and 13 draws to",destination,"\n")
