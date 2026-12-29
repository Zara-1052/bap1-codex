# Rscript verification/contacts/check_97g08.R from research/R
# Compare each rounded occurrence. Calendar times and slide references are
# provenance. All displayed effect sizes and thresholds remain in scope.
source("verification/contacts/discussion_numbers.R")
tables <- "97_gene_discussion/tables"
quantities <- fread(file.path(tables,"meeting_values.tsv"))
values <- setNames(quantities$value,paste(quantities$topic,quantities$quantity,sep="."))
ids <- c(1,4,5,6,7,27,28)
passages <- c(release_text(ids),html_text(13:17))
for (k in 13:17) {
  title <- xml2::xml_find_first(web,paste0("//section[@id='s",k,"']//h1"))
  passages[[paste0("html",k,"_title")]] <- xml2::xml_text(title)
}
passages <- lapply(passages,function(x) gsub("slide (7|28)\\b","",x,perl=TRUE))
population <- function(...) paste0("population.",c(...))
overall <- function(...) paste0("overall.",c(...))
gaps <- function(...) paste0("gaps.",c(...))
balance <- function(...) paste0("balance.",c(...))
peaks <- function(...) paste0("peak.",c(...))
ATAC <- function(...) paste0("ATAC.",c(...))
shared <- function(...) paste0("shared.",c(...))
measure <- function(assay) paste0(assay,".",c("high","low","gap","lo","hi"))
claims <- list(
  release1_title=population("top"),
  release1_n2=population("genes","top","kb"),
  release1_n3=c(gaps("between_control","between_mutant"),population("top"),
                gaps("local_control","local_mutant")),
  release1_n4=overall("top_control","top_mutant","bottom_control","bottom_mutant"),
  release4_lead=gaps("adult"),
  release4_body=population("top","other"),
  release4_end=gaps("P12"),
  release4_n2=population("bins","genes","kb","per_tail"),
  release4_n3=c(gaps("adult"),population("confidence_percent"),gaps("adult_lo","adult_hi","other")),
  release4_n4=c(gaps("age","age_lo","age_hi"),"H.high_loss","H.low_loss"),
  release5_sub=population("top"),
  release5_data2=c("H.low","H.high"),
  release5_data3=c("T.low","T.high"),
  release5_data4=c("F.low","F.high"),
  release5_n3=c("F.high_loss","F.low_loss","T.high","T.low_loss"),
  release5_n4=c("terms.amount","terms.composition"),
  release6_data2=c(population("top","other"),balance("all")),
  release6_data3=balance("top","other","common"),
  release6_data4=balance("top","other","weighted"),
  release6_n2=balance("width"),
  release6_n3=c(balance("all","common","top","other","weighted"),population("confidence_percent"),
                balance("lo","hi")),
  release7_sub=peaks("genes"),
  release7_lead=peaks("inside","rest"),
  release7_end=peaks("early"),
  release7_n2=peaks("age","lo","hi"),
  release7_n3=peaks("defined","share_loss_inside","share_loss_rest"),
  release7_n5=c(peaks("control_inside","control_rest"),ATAC("genes")),
  release27_sub=shared("sites","genes","mice"),
  release27_data1=population("confidence_percent"),
  release27_data2=measure("EM"),
  release27_data3=measure("evoC"),
  release27_n1=shared("high","low"),
  release27_n4=population("top"),
  release28_sub=ATAC("genes"),
  release28_data2=ATAC("all_inside","all_rest","all_gap"),
  release28_data3=ATAC("open_inside","open_rest","open_gap"),
  release28_n3=ATAC("inside_change","lower","upper"),
  html13=c(peaks("genes","inside","rest","total_inside","total_rest","age"),
           population("confidence_percent"),peaks("lo","hi")),
  html14=c(ATAC("genes","all_rest","all_gap","open_rest","open_gap","lower","upper"),
           peaks("control_inside","control_rest")),
  html15=c(population("genes"),gaps("between_control","between_mutant"),population("top"),
           overall("top_P12_control","top_control","top_P12_mutant","top_mutant","bottom_change")),
  html16=c("T.high","T.low","H.high","H.low",gaps("local_control","local_mutant","adult",
           "adult_lo","adult_hi","P12","age","age_lo","age_hi"),population("kb")),
  html16_title=population("top"),
  html17=c(population("top","other"),balance("all","top","other","weighted","lo","hi"),
           shared("sites","genes"),"evoC.gap","EM.gap"))
observed <- compare_display(passages,claims,values)
write_precise(observed,"verification/contacts/97g08_claims.tsv")
print(observed[agree==FALSE])
source_lines <- c(readLines(file.path(build,"science.mjs")),readLines(file.path(build,"interpretation.mjs")))
for(i in ids) for(note in release[[i]]$n) stopifnot(any(grepl(note,source_lines,fixed=TRUE)))
roster <- fread(file.path(tables,"shared_mice.tsv"))
support <- fread(file.path(tables,"ranking_support.tsv"))
genes <- fread(file.path(tables,"peak_genes.tsv.gz"))
assays <- fread(file.path(tables,"matched_chemistries.tsv"))
stopifnot(all(roster$mice==3L),all(table(roster$condition)==4L),
          min(support$min_positions)==6L,min(genes$inside_sites,genes$rest_sites)>=10,
          assays[startsWith(measure,"EM_"),sum(gap>0)]==4L,
          all(values[["ATAC.rest_change"]]>1.9,values[["ATAC.rest_change"]]<2),
          grepl("slide 7",release[[28]]$n[[1]],fixed=TRUE),
          grepl("slide 28",release[[7]]$n[[5]],fixed=TRUE))
result <- observed[,.(checked=.N,matched=sum(agree),changed=sum(!agree)),by=.(slide=sub("_.*","",location))]
print(result)
write_precise(result,"verification/contacts/97g08.tsv")
if(any(!observed$agree)) stop("Inspect the listed discrepancies")
cat("All 35 speaker notes located in the supplied build sources.\n")
