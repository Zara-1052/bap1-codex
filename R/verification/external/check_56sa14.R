# Rscript verification/external/check_56sa14.R
# Directly audit both the printed panel and the figure, earlier
# maxima and identical estimates repeated in three sensitivity tables.
source("verification/external/strand_audit.R")
study <- dirname(audit_reference)
get_data <- function(file) read_tsv(file.path(strand_tables,paste0(file,".tsv")))
observed <- get_data("pilot_summary")
for (i in seq_len(nrow(observed))) {
  row <- observed[i,]
  if (row$pair=="mean") next
  matched <- get_data("matching")
  matched <- subset(matched,pair==row$pair & measure==row$measure & spec=="joint" & weight=="none" & score=="A")
  ordinal <- get_data("ordinal")
  ordinal <- subset(ordinal,pair==row$pair & kind==row$measure & design=="ordinal")
  context <- get_data("context")
  context <- subset(context,pair==row$pair & measure==row$measure & metric=="joint")
  for (check in list(matched,ordinal,context)) {
    fields <- c("estimate","se","lo","hi")
    stopifnot(nrow(check)==1L,max(abs(check[fields]-row[fields]))<1e-10)
  }
}
for (file in c("effects","contrasts","context","matching","ordinal","signs","coverage")) {
  z <- get_data(file)
  stopifnot(all(is.finite(as.matrix(z[c("estimate","lo","hi")]))),
           all(z$lo<=z$estimate & z$estimate<=z$hi))
}
ref <- read_tsv(file.path(audit_reference,"context.tsv"))
x <- read_tsv("56_strand_audit/figures/paired_slopes.tsv")
x$metric <- ifelse(x$model=="Joint scores","joint","pooled_bias")
fields <- c("measure","pair","metric","estimate","lo","hi","se")
ev <- compare_tables(x[fields],ref[ref$metric %in% c("joint","pooled_bias"),fields],"plotted",
        fields[1:3],fields[-(1:3)],1e-9)
lines <- grep("^\\| (3139|3200|Equal pair mean)",readLines(file.path(study,"README.md")),value=TRUE)
stopifnot(length(lines)==3L)
printed <- list()
for (i in 1:3) {
  pair <- c("1","2","mean")[i]
  a <- observed[observed$pair==pair & observed$measure=="both",]
  b <- observed[observed$pair==pair & observed$measure=="single",]
  value <- c(if (i!=3L) c(a$first,a$second),a$estimate,a$lo,a$hi,b$estimate,b$lo,b$hi)
  string <- paste(strsplit(lines[i],"|",fixed=TRUE)[[1]][-(1:2)],collapse=" ")
  string <- gsub("−","-",string,fixed=TRUE)
  quoted <- as.numeric(regmatches(string,gregexpr("[+ -]?[0-9]+[.][0-9]+",string))[[1]])
  stopifnot(length(value)==length(quoted))
  printed[[i]] <- data.frame(pair,field=tail(c("control","mutant","both","both_lo","both_hi","single",
             "single_lo","single_hi"),length(value)),quoted,value,display=round(value,2))
}
table <- dplyr::bind_rows(printed)
print(subset(table,quoted!=display))
write_precise(table,"verification/external/56sa14_numbers.tsv")
log <- readLines(file.path(study,"logs/verify.log"))
maxima <- read_tsv(file.path(strand_history,"chromosome_maxima.tsv"))
for (i in 1:nrow(maxima)) {
    prior <- grep(paste0("^",maxima$sample[i]," +"),log,value=TRUE)
    stopifnot(length(prior)==2L,as.numeric(sub(".* ","",prior[1]))==maxima$summed_maxima[i])
}
for (file in list.files(study,pattern="[.]py$",full.names=TRUE)) {
  run <- readLines(file.path(study,"logs",sub("[.]py$",".log",basename(file))))
  stopifnot(any(startsWith(run,file_sha(file))),endsWith(tail(run,1),"exit=0"))
}
counts <- get_data("counts")
stopifnot(nrow(counts)==76,all(tapply(counts$cg,counts$sample,sum)==11779965L),
       max(abs(get_data("reconciliation")$error))<4e-10)
print(colSums(get_data("raw_libraries")[c("rows","autosomal")]))
cat("Maximum error from printed primary slopes",max(abs(get_data("reconciliation")$error)),"\n")
save_comparison(ev,"verification/external/56sa14.tsv")
