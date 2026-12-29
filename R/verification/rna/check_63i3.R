# From research/R   Rscript verification/rna/check_63i3.R
# The exact earlier source revisions do not survive. Compare every
# available library and pooled row as printed, before later exclusions.
source("verification/rna/retention_checks.R")
common <- c("library","label","core","flank_B","retB","retB_lo","retB_hi","stateA","stateB","flag")
first <- c("library","group","label","core","flank_B","retA",common[5:10],"atoh1_ratio","atoh1_call")
second <- c(common,"vsMB","vsMB_lo","vsMB_hi","class2","atoh1_ratio","atoh1_call","atoh1_scope","sex_call_data")
fields <- list(first,second,c(second,"verdict"))
normalize <- function(x) trimws(gsub("[[:space:]]+"," ",x))
log_rows <- function(x) {
  categorical <- c("flag","atoh1_call","sex_call_data")
  for (name in names(x)) {
    v <- x[[name]]
    if (is.numeric(v)) v <- sprintf("%.3g",v)
    v[is.na(x[[name]])] <- if (name %in% categorical) "" else "NaN"
    x[[name]] <- v
  }
  normalize(do.call(paste,x))
}
checks <- list()
for (i in 1:3) {
  name <- paste0("prelim",i)
  log <- readLines(file.path(study,paste0("analyze_prelim",c("","2","3")[i],".log")))
  mark <- grep("^ +group  +n_ctrl",log)
  lines <- normalize(log[seq_len(mark-1L)])
  new <- read_tsv(historical,name)
  lines <- lines[sub(" .*","",lines) %in% new$library]
  new <- new[match(sub(" .*","",lines),new$library),]
  stopifnot(nrow(new)==245L,!anyDuplicated(new$library))
  checks[[name]] <- data.frame(table=name,id=new$library,archived=lines,current=log_rows(new[fields[[i]]]))
  estimates <- read_tsv(historical,paste0(name,"_marks"))
  lines <- normalize(log[mark+seq_len(nrow(estimates))])
  estimates <- estimates[match(sub(" .*","",lines),estimates$group),]
  checks[[paste0(name,"_marks")]] <- data.frame(table=paste0(name,"_marks"),
    id=estimates$group,archived=lines,current=log_rows(estimates))
}
result <- do.call(rbind,checks)
result$pass <- result$archived==result$current
write.table(result,"verification/rna/63i3.tsv",quote=FALSE,row.names=FALSE,sep="\t")
print(with(result,table(table,pass)))
if (!all(result$pass)) {
  print(head(subset(result,!pass),3))
  stop("See 63i3.tsv")
}
