# 97_explanations/section_97ex08_gene_and_peak_amounts.R
# Can 5hmCG increase while its share of modified CG decreases?
# Unit    Full coding span or H2AK119ub peak in each adult DNA pool.
# Inputs  38a corrected 07c counts, vM25 labels and extended masks,
#         45a library labels. Compare this route with 86a–c.
# Outputs 97_explanations/tables/amount_{eligibility.tsv.gz,by_pair.tsv.gz,
#         means.tsv,summary.tsv}.
# From research/R in mariner_env run   Rscript 97_explanations/section_97ex08_gene_and_peak_amounts.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_explanations/tables"
genes <- as.data.frame(readRDS("38_gene_contacts/tables/genes.rds"))
peaks <- as.data.frame(readRDS("38_gene_contacts/tables/peaks.rds"))
adult <- subset(read.delim("45_acquisition/tables/libraries.tsv"),stage=="adult")
threshold <- 50000L
example <- "Kirrel3"

# 1. The nonoverlap rule refers to the complete protein-coding
# annotation. Full gain peaks can lie inside or outside these genes.
# Excluded regions remain in the eligibility table by corrected ID.
stopifnot(!anyDuplicated(genes$row_id),!anyDuplicated(peaks$row_id))
candidates <- bind_rows(genes %>% mutate(unit="genes",chosen=width>=threshold & isolated),
                        peaks %>% mutate(unit="peaks",chosen=Annotation=="K119ub_Up"))
stopifnot(all(candidates$start==candidates$zero_based_start),
          all(candidates$end==candidates$exclusive_end))
counts <- function(field) {
  x <- as.matrix(candidates[paste(adult$sample_id,field,sep="_")])
  colnames(x) <- adult$sample_id
  x
}
depth <- counts("total_c")
m <- counts("mc")
h <- counts("hmc")
modified <- counts("modc")
typed <- m+h
eligible <- candidates %>% transmute(unit,row_id,chrom,start,end,Annotation,gene_id,name,
         eligible,clean_v2,chosen,defined=rowSums(typed>0)==ncol(typed),
         before=eligible & clean_v2 & chosen,selected=before & defined)
print(eligible %>% count(unit,eligible,clean_v2,chosen,defined))
print(head(filter(eligible,before,!defined)))
write_precise(eligible,file.path(out,"amount_eligibility.tsv.gz"))

# 2. M and H refer to the same callable denominator. Total T includes
# modified calls without a subtype. The share F instead divides by
# M+H and therefore requires a positive typed count in every pool.
ok <- which(eligible$selected)
stopifnot(min(depth[ok,])>0,min(typed[ok,])>0,all(typed[ok,]<=modified[ok,]),
    all(modified[ok,]<=depth[ok,]))
p <- list(M=100*m[ok,]/depth[ok,],H=100*h[ok,]/depth[ok,],
          T=100*modified[ok,]/depth[ok,],S=100*typed[ok,]/depth[ok,],
          F=100*h[ok,]/typed[ok,])
p$untyped <- p$T-p$S
j <- which(eligible$name[ok]==example)
stopifnot(length(j)==1L)
print(data.frame(sample=adult$sample_id,depth=depth[ok[j],],typed=typed[ok[j],],
        M=p$M[j,],H=p$H[j,],T=p$T[j,],F=p$F[j,],row.names=NULL))

# 3. Subtract the control in the same sex and batch. Retain the
# four individual paired differences for every contributing interval.
adult$pair <- paste0(toupper(substr(adult$sex,1,1)),adult$batch)
stopifnot(all(table(adult$pair,adult$condition)==1L))
differences <- list()
for (pair in unique(adult$pair)) {
  a <- adult$sample_id[adult$pair==pair & adult$condition=="control"]
  b <- adult$sample_id[adult$pair==pair & adult$condition=="mutant"]
  changes <- lapply(p,function(x) x[,b]-x[,a])
  differences[[pair]] <- data.frame(eligible[ok,c("unit","row_id")],pair,as.data.frame(changes))
}
by_pair <- bind_rows(differences)
stopifnot(max(abs(by_pair$T-by_pair$M-by_pair$H-by_pair$untyped))<1e-10)
write_precise(by_pair,file.path(out,"amount_by_pair.tsv.gz"))

# 4. Give each interval equal weight. The averages need not describe
# every gene or every region. A missing share excludes the entire
# interval for this comparison, even from its total-change estimate.
means <- by_pair %>% group_by(unit,pair) %>%
  summarise(n=n(),across(c(M,H,S,T,F,untyped),mean),.groups="drop")
summary <- means %>% group_by(unit) %>%
  summarise(intervals=unique(n),across(c(M,H,S,T,F,untyped),mean),.groups="drop")
print(as.data.frame(summary))
write_precise(means,file.path(out,"amount_means.tsv"))
write_precise(summary,file.path(out,"amount_summary.tsv"))
cat("Saved changes in percentage points per gene or per full peak in",out,"\n")
