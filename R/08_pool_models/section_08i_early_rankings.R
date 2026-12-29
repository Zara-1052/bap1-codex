# 08_pool_models/section_08i_early_rankings.R
# Are the P20 fifths from chapter 47 still informative when we apply
# five adult tests to the release with integer counts?
# Unit: one P12-selected vM25 gene in one fixed P20 fifth.
# Inputs: 47l and 47m genes, 08e adult decisions under both designs.
# Outputs: 08_pool_models/tables/quintiles.tsv and ranked_calls.tsv.gz
# Working directory: research/R
# Rscript 08_pool_models/section_08i_early_rankings.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
tables <- "08_pool_models/tables"
activity <- "47_progression/tables"
keys <- c("chrom","start","end","name")
read_activity <- function(file) data.table::fread(file.path(activity,file),data.table=FALSE,na.strings="NA")
genes <- read_activity("switch_genes.tsv.gz")
published <- read_activity("switch_quintile_ids.tsv.gz") %>% filter(population=="P12_both")
ranking <- inner_join(published[c("id","group")],genes[c("id",keys)],by="id",relationship="one-to-one")
stopifnot(nrow(ranking)==sum(genes$early_class),setequal(ranking$id,genes$id[genes$early_class]))
print(count(ranking,group))

# 1. The per-release row numbers differ. Use the chromosome, both
# original endpoints and name, even when a symbol occurs twice.
adult <- readRDS(file.path(tables,"genes_sex_batch_decisions.rds"))
missing <- anti_join(ranking,adult,by=keys)
print(missing)
stopifnot(!nrow(missing))
paired <- inner_join(ranking,adult,by=keys,relationship="one-to-one")
print(paired %>% filter(name=="Xkr4") %>%
     dplyr::select(name,id,source_idx,group,mc_delta,hmc_delta,mc_edgeR_q,hmc_edgeR_q))

# 2. The historical ranking test used signs of descriptive mean
# differences, then both q-value cutoffs. The separate stage-matched
# edgeR comparison in 08j takes the fitted coefficient signs instead.
rank_calls <- function(rows,method) {
  m <- rows[[paste0("mc_",method,"_q")]]
  h <- rows[[paste0("hmc_",method,"_q")]]
  data.frame(rows[c("id","source_idx","group","mc_delta","hmc_delta","modc_delta")],
             method,mc_q=m,hmc_q=h,
             called=!is.na(m) & !is.na(h) & m<.05 & h<.05,
             opposite=rows$mc_delta>0 & rows$hmc_delta<0,
             same=rows$mc_delta<0 & rows$hmc_delta>0)
}
edge <- rank_calls(paired,"edgeR")
print(edge %>% group_by(group) %>% summarise(genes=n(),reverse=sum(called & opposite),retain=sum(called & same)))

# 3. Keep the fixed adult model, the scaled Wald model and both
# transformed and raw fraction fits separate. Each keeps its own BH
# family. Refit information is in 08b and 08c.
methods <- c("edgeR","percent","asin","fixed","scaled")
outcomes <- list()
for (design in c("sex","sex_batch")) {
  fits <- readRDS(file.path(tables,paste0("genes_",design,"_decisions.rds")))
  all <- inner_join(ranking,fits,by=keys,relationship="one-to-one")
  stopifnot(identical(all$source_idx,paired$source_idx))
  for (test in methods) outcomes[[paste(design,test)]] <- data.frame(design,rank_calls(all,test))
}
decisions <- bind_rows(outcomes)
summary <- decisions %>% group_by(design,group,method) %>%
  summarise(n=n(),reverse=sum(called & opposite),retain=sum(called & same),
            point_reverse=sum(opposite),point_retain=sum(same),
            m_mean=mean(mc_delta),h_mean=mean(hmc_delta),s_mean=mean(modc_delta),.groups="drop") %>%
  arrange(design,group,match(method,methods))
print(filter(summary,group %in% c(1,5),design=="sex_batch"))
write_precise(summary,file.path(tables,"quintiles.tsv"),11)
write_precise(decisions,file.path(tables,"ranked_calls.tsv.gz"))
cat("Wrote all model and gene combinations to",tables,"\n")
