# 53_sequence/section_53b_methyltransferases.R
# Which sequence rankings are reproducible from the DNMT3A, DNMT3B and DNMT1 tables?
# Unit: one oriented sequence with a central CpG, before seeing lab outcomes.
# Inputs: 53a catalogs, retained Gao activity and figure workbooks and DNMT1 data.
# Outputs: 53_sequence/tables/{methyltransferases.rds,gao_*.tsv,ratio_discrepancy.tsv,maintenance_audit.tsv}
# Working directory: research/R
# Rscript 53_sequence/section_53b_methyltransferases.R

suppressPackageStartupMessages(library(dplyr))
source("53_sequence/sequence_preferences.R")
tables <- "53_sequence/tables"
gao <- supplement("dnmt","PMC7335073","MOESM4")
figure_source <- supplement("dnmt","PMC7335073","MOESM5")
maintenance <- supplement("dnmt1","PMC7381644","MOESM4")
letters4 <- c("A","C","G","T")
examples <- c("ATTCGATG","AGGCGCCC")
stopifnot(identical(readxl::excel_sheets(gao),c("Activity data","eRRBS data")))

# 1. The sheets encode uncertainty in the background colour. Retain the
# positive reported values, flag the yellow cells and later repeat after
# excluding both orientations of each affected sequence.
read_activity <- function(sheet) {
  values <- readxl::read_excel(gao,sheet=sheet,range="A5:H4100",col_names=FALSE,.name_repair="minimal")
  word <- clean_word(values[[1]])
  stopifnot(identical(word,contexts(3)),all(word==clean_word(values[[4]])),all(word==clean_word(values[[7]])))
  addresses <- c(paste0("B",5:4100),paste0("E",5:4100))
  limit <- matrix(limit_cells(gao,sheet,addresses),ncol=2)
  result <- data.frame(context=word,A=values[[2]],B=values[[5]],
                       limit_A=limit[,1],limit_B=limit[,2],ratio=values[[8]])
  stopifnot(min(result$A,result$B)>0,max(abs(result$B/result$A-result$ratio))<1e-8)
  result
}
activity <- read_activity(1)
rescue <- read_activity(2)
print(colSums(activity[c("limit_A","limit_B")]))
stopifnot(!any(rescue$limit_A | rescue$limit_B))
results <- activity %>% left_join(select(rescue,context,rescue_A=A,rescue_B=B),
                                  by="context",relationship="one-to-one")

# 2. Is the ratio printed for Figure 1e the B/A value in the activity
# sheet? Match context strings before assessing ranks. The individual A
# and B measurements define the predictors.
figure <- readxl::read_excel(figure_source,sheet="1e",range="A3:B4098",col_names=c("context","figure"))
figure$context <- clean_word(figure$context)
stopifnot(setequal(figure$context,results$context))
results <- results %>% left_join(figure,by="context",relationship="one-to-one") %>%
  mutate(ratio_rank=rank(-ratio),figure_rank=rank(-figure))
print(sum(abs(results$ratio-results$figure)<=1e-8))
variables <- c("A","B","rescue_A","rescue_B","ratio","figure")
correlations <- data.frame(variable=variables,cor(results[variables]),row.names=NULL)
i <- match(examples,results$context)
rc <- match(reverse_word(examples),results$context)
ranks <- data.frame(context=examples,cited_rank=c(131,4092),supplement_rank=results$ratio_rank[i],
      figure1e_rank=results$figure_rank[i],ratio_rank_rc=results$ratio_rank[rc],
      figure1e_rank_rc=results$figure_rank[rc])
print(ranks)
print(correlations)
write_precise(ranks,file.path(tables,"ratio_discrepancy.tsv"))
write_precise(correlations,file.path(tables,"gao_correlations.tsv"))

# 3. The first check compared the ordering of the four whole-sheet
# means with a claim about the best substrates. Keep those means beside
# the actual composition of the top sequences. Preserve sheet order at ties.
preferences <- list()
for (source in variables[1:4]) {
  ordered <- order(-results[[source]],seq_len(nrow(results)))
  for (top in c(50,100,200,4096)) {
    best <- results[ordered[seq_len(top)], ]
    for (right in letters4) {
      selected <- substr(best$context,6,6)==right
      values <- best[[source]][selected]
      preferences[[length(preferences)+1L]] <- data.frame(source,top,right,n=length(values),
                            avg=if (length(values)) mean(values) else NA_real_)
    }
  }
}
counts <- bind_rows(preferences)
print(filter(counts,source %in% c("A","B"),top %in% c(50,4096)))
write_precise(counts,file.path(tables,"gao_preference_check.tsv"))

# 4. Maintenance is recorded as ordered bins, so do not treat the
# spacing of assigned scores as measured catalytic rates. Compare all
# three advertised sources and preserve the alternative label at each word.
read_buckets <- function(sheet) {
  x <- readxl::read_excel(maintenance,sheet=sheet,range="A4:B259",col_names=c("context","bucket"))
  x$context <- clean_word(x$context)
  x
}
a <- read_buckets("6a")
b <- read_buckets("6b")
c6 <- read_buckets("6c")
stopifnot(identical(a,b),all(a$context==c6$context),setequal(a$context,contexts(2)))
different <- a$bucket!=c6$bucket
print(table(sheet_6a=a$bucket,sheet_6c=c6$bucket))
stopifnot(all(a$bucket[different]=="0.8-1" & c6$bucket[different]=="0.6-0.8"))
buckets <- c("<0.4","0.4-0.6","0.6-0.8","0.8-1",">1")
maintenance_scores <- data.frame(c6,D1=match(c6$bucket,buckets),alternative=match(a$bucket,buckets))
stopifnot(!is.unsorted(maintenance_scores$D1),!anyNA(maintenance_scores))
check <- data.frame(context=c("TACGTA","TCCGTA","CCCGGA","CGCGAG","TACGGA","GGCGGC"),
                    cited_rank=c(1,2,170,254,32,177))
check$bucket <- c6$bucket[match(check$context,c6$context)]
check$reversed_sheet_order <- match(check$context,rev(c6$context))
print(check)
write_precise(check,file.path(tables,"maintenance_audit.tsv"))
saveRDS(list(denovo=results,maintenance=maintenance_scores),file.path(tables,"methyltransferases.rds"))
cat("Saved",nrow(results),"8-mers and",nrow(maintenance_scores),"6-mers in",tables,"\n")
