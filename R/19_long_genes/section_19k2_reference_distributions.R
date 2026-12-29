# 19_long_genes/section_19k2_reference_distributions.R
# Does a positive effect column identify increased RNA in purified granule data?
# Unit    One RefSeq row, then a unique supported match to an M10 gene
# Inputs  19k deposited file identities, curated matches, conflicts and GSE95583 and S2 files
# Outputs 19_long_genes/tables/mellen_{effect_rows,effect_summary,overlap_summary,selection_steps}*
# From research/R in mariner_env run   Rscript 19_long_genes/section_19k2_reference_distributions.R

suppressPackageStartupMessages({library(readxl);library(dplyr)})
source("shared/precision.R")
tables <- "19_long_genes/tables"
folder <- "/data2/codex/work/downloads/mellen"
inventory <- read.delim(file.path(tables,"mellen_files.tsv"))
metadata <- read.delim(file.path(tables,"mellen_supplements.tsv"))
mecp <- "pnas.1708044114.sd02.xlsx"
dnmt <- grep("^GSE95583_Dnmt.*genes",inventory$file,value=TRUE)
stopifnot(length(dnmt)==1L)
for (name in c(mecp,dnmt)) {
  source_file <- if (name==mecp) metadata else inventory
  expected <- unique(source_file$sha256[source_file$file==name])
  stopifnot(length(expected)==1L,expected==digest::digest(file=file.path(folder,name),algo="sha256"))
}

# 19k2.1  Keep the printed effect beside the observation that gives direction
# The MeCP2 workbook has the RefSeq accession in column B and the
# effect and RNA means in O:Q. Dnmt3a uses a separate deposited file.
# Preserve each table's original gene universe, including missing means.
sheet <- read_xlsx(file.path(folder,mecp),range="A3:Q31165",col_names=FALSE,
                   .name_repair="minimal",col_types=c("text","text","text","numeric","numeric",
                                                      "text",rep("numeric",11)))
null <- data.frame(name=sheet[[1]],refseq=sheet[[2]],effect=sheet[[15]],wt=sheet[[16]],mut=sheet[[17]])
null <- null[rowSums(!is.na(null))>0L,]
raw <- read.delim(file.path(folder,dnmt),check.names=FALSE,quote="",na.strings=c("","NA"))
deletion <- data.frame(name=raw[["Gene name"]],refseq=raw[["Refseq ID"]],
              effect=raw[["Dnmt3a cKO Effect size"]],wt=raw[["Dnmt3a wt RNA-Seq RPKM"]],
              mut=raw[["Dnmt3a cKO RNA-Seq RPKM"]])
deletion <- deletion[rowSums(!is.na(deletion))>0L,]
stopifnot(!anyNA(null$refseq),!anyNA(deletion$refseq),
          !anyDuplicated(null$refseq),!anyDuplicated(deletion$refseq))
effects <- bind_rows(MeCP2_null=null,Dnmt3a_cKO=deletion,.id="target") %>%
  mutate(difference=mut-wt,
         sign_agrees=sign(effect)==sign(difference))
print(head(filter(effects,target=="Dnmt3a_cKO",effect>0,difference<0)))
print(filter(effects,is.na(difference)))
write_precise(effects,file.path(tables,"mellen_effect_rows.tsv.gz"))

# 19k2.2  Summarize each column with its own denominator
# The RNA difference is mutant minus wild type in RPKM. Its scale
# differs from the deposited effect field. Sample SD uses n minus one.
summarize_column <- function(x) {
  x <- x[is.finite(x)]
  values <- c(length(x),mean(x),sd(x),quantile(x,c(0,.25,.50,.75,1),names=FALSE))
  data.frame(statistic=c("count","mean","sd","min","q25","median","q75","max"),value=values)
}
summary_rows <- list()
for (target in unique(effects$target)) {
  d <- effects[effects$target==target,]
  a <- summarize_column(d$effect)
  b <- summarize_column(d$difference)
  summary_rows[[target]] <- data.frame(target,statistic=a$statistic,effect=a$value,difference_rpkm=b$value)
}
summary_table <- bind_rows(summary_rows)
print(summary_table)
write_precise(summary_table,file.path(tables,"mellen_effect_summary.tsv"))

# 19k2.3  Which references survive the coordinate tests?
# The 80% overlap floor uses the longer span, whereas the Jaccard
# denominator is the union. The two thresholds need not be equal.
joined <- read.delim(file.path(tables,"mellen_candidates.tsv.gz"))
lengths <- read.delim(file.path(tables,"mellen_length_conflicts.tsv.gz"))
choice <- read.delim(file.path(tables,"mellen_before_length_filter.tsv.gz"))
ambiguous <- read.delim(file.path(tables,"mellen_ambiguous.tsv"))
kept <- readRDS(file.path(tables,"mellen_matched_unrounded.rds"))
steps <- data.frame(step=c("unique M10 after key join","invalid CG sum rows","conflicting released lengths",
        "one candidate per gene before length filter","after length filter","ambiguous best records","one-to-one"),
        n=c(n_distinct(joined$gid),sum(joined$sum_ref>1.00001),nrow(lengths),nrow(choice),
            nrow(kept)+nrow(ambiguous),nrow(ambiguous),nrow(kept)))
print(steps)
print(ambiguous[c("gid","refseq","name")])
print(kept[which.min(kept$jaccard),c("gid","refseq","minimum_overlap","jaccard")])
distribution <- kept %>% group_by(strand) %>% summarise(
  genes=n(),smallest=min(jaccard),q01=quantile(jaccard,.01),
  median=median(jaccard),q99=quantile(jaccard,.99),.groups="drop")
print(distribution)
write_precise(distribution,file.path(tables,"mellen_overlap_summary.tsv"))
write_precise(steps,file.path(tables,"mellen_selection_steps.tsv"))
cat("Saved raw directions, summary statistics and RefSeq support in",tables,"\n")
