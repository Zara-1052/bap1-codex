# 65_methylation_context/section_65m17b_a_single_symbol.R
# Which Entrez entry accounts for the small difference between the two tested-universe analyses?
# Unit    A gene symbol with more than one interval, followed by each affected GO term.
# Inputs  65m01 laboratory DMR rows, 65m16 Entrez sets, 65m17 saved annotations and models.
# Outputs 65_methylation_context/tables/go_{membership_delta,term_delta}.tsv.
# From research/R in mariner_env run   Rscript 65_methylation_context/section_65m17b_a_single_symbol.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_context/biological_process.R")
sets <- readRDS(file.path(tables,"go_inputs.rds"))
catalog <- readRDS(file.path(tables,"go_annotations.rds"))
models <- readRDS(file.path(tables,"go_terms.rds"))
d <- read.delim(file.path(tables,"go_gene_rows.tsv.gz"),colClasses=c(entrez="character"))
old <- readRDS(file.path(tables,"tested.rds"))$genes

# 1. Align the entire universe first, including genes with no term.
# Keep every tested row for symbols gained or lost between selections.
first_ids <- sets$primary$lab
any_row <- sets$alternate$autosomal
stopifnot(setequal(sets$primary$universe,sets$alternate$universe))
i <- match(d$row,old$row)
disagreement <- d %>% mutate(in_first=entrez %in% first_ids,in_any=entrez %in% any_row,
                lab_q=old$mc_qauto[i],original_change=100*old$mc_delta[i]) %>%
  filter(in_first!=in_any) %>% select(name,entrez,row,chrom,start,end,first,lab_q,
                 original_change,recount_change=delta,in_first,in_any)
stopifnot(setequal(disagreement$entrez,c(setdiff(first_ids,any_row),setdiff(any_row,first_ids))))
print(disagreement)
write_precise(disagreement,file.path(tables,"go_membership_delta.tsv"))

# 2. Change only membership. Keep the same term size cutoffs, strict
# significance rule and tested background in both calculations.
updated <- process_test(any_row,catalog,sets$primary$universe)
earlier <- models$lab_tested$values
independent <- models$auto_tested$values
stopifnot(identical(updated$values$ID,independent$ID),
          all(updated$values$significant==independent$significant))
term_shift <- inner_join(earlier,updated$values,by=c("ID","Description"),
         suffix=c("_first","_any"),relationship="one-to-one") %>%
  filter(significant_first!=significant_any)
print(term_shift[c("Description","p.adjust_first","p.adjust_any")])
write_precise(term_shift,file.path(tables,"go_term_delta.tsv"))
cat("Saved",nrow(disagreement),"feature rows and",nrow(term_shift),"changed enrichment calls in",tables,"\n")
