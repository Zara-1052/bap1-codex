# 65_methylation_context/section_65m16_gene_sets.R
# Why are there two slightly different sets of genes with more 5mCG in mutants?
# Unit    Tested gene row, gene symbol, and Entrez identifier for each selection.
# Inputs  65m01 laboratory BEDs, 65m03b model handoff, 65m08 mark-specific rows.
# Outputs 65_methylation_context/tables/{go_inputs.rds,go_gene_rows.tsv.gz,go_mapping.tsv,
#         go_gene_changes.tsv,go_draws.rds,go_deciles.tsv}.
# From research/R in mariner_env run   Rscript 65_methylation_context/section_65m16_gene_sets.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_context/biological_process.R")
all <- readRDS(file.path(tables,"tested.rds"))$genes
features <- readRDS(file.path(tables,"per_feature.rds"))
models <- readRDS(file.path(tables,"compact_models.rds"))
seed <- 20261219L
other_seed <- 7L

# 1. In the autosomal count audit each symbol uses its first occurrence
# in tested order. Call direction comes from the new counts. Information
# was read from a file with six significant digits before making deciles.
mc <- features %>% filter(mark=="mc",context=="genes")
edge <- models %>% filter(mark=="mc",context=="genes",method=="edgeR",chrom_class=="auto")
stopifnot(identical(mc$row,edge$row))
mc$name <- all$name[match(mc$row,all$row)]
mc$lab_up <- mc$lab_call==1 & mc$delta>0
mc$edger_up <- edge$q<.05 & edge$beta>0
mc$first <- !duplicated(mc$name)
map <- symbol_map(mc$name)
mc$entrez <- map$ENTREZID[match(mc$name,map$SYMBOL)]
print(table(first=mc$first,mapped=!is.na(mc$entrez)))
print(head(mc[is.na(mc$entrez),c("name","row","lab_up","edger_up")]))
write_precise(mc,file.path(tables,"go_gene_rows.tsv.gz"))
write_precise(map,file.path(tables,"go_mapping.tsv"))
g <- mc %>% filter(first,!is.na(entrez))
g$logN <- significant_digits(g$logN,6L)
g$dec <- as.integer(cut(g$logN,quantile(g$logN,seq(0,1,.1)),include.lowest=TRUE))
need <- table(factor(g$dec[g$lab_up],levels=1:10))
print(table(g$dec,g$lab_up))

# 2. Match on decile before testing enrichment. Each sample is drawn
# without replacement within its deciles. Reuse the first three sets
# against the alternative background for a direct denominator check.
set.seed(seed)
samples <- vector("list",12L)
for (k in seq_along(samples)) {
  samples[[k]] <- unlist(lapply(1:10,function(j) sample(g$entrez[g$dec==j],need[j])))
}
primary <- list(universe=g$entrez,lab=g$entrez[g$lab_up],edge=g$entrez[g$edger_up])

# 3. Independently select across chromosomes by lowest archived q per
# symbol. For the autosome-only verification select by the earlier BED
# direction and any passing row. Map identifiers after selection.
ordered <- all[order(all$mc_q),]
dedup <- ordered[!duplicated(ordered$name),]
selected <- unique(with(dedup,name[mc_q<.05 & mc_delta>0]))
auto <- all %>% filter(Chromosome %in% autosomes)
positive <- unique(with(auto,name[mc_qauto<.05 & mc_delta>0]))
mapped <- function(symbols) {
  x <- symbol_map(symbols)
  unique(x$ENTREZID[!is.na(x$ENTREZID)])
}
alternate <- list(all=mapped(selected),autosomal=mapped(positive),universe=mapped(auto$name))
auto$logN <- log10(auto$num_contexts*auto$mean_coverage)
auto$dec <- cut(auto$logN,quantile(auto$logN,0:10/10),include.lowest=TRUE,labels=FALSE)
first <- auto[!duplicated(auto$name),]
want <- table(first$dec[first$name %in% positive])
set.seed(other_seed)
other <- unlist(lapply(names(want),function(d)
  sample(first$name[first$dec==as.integer(d)],want[[d]])))
alternate$sample <- mapped(other)
print(lengths(primary))
print(lengths(alternate))
changes <- mc %>% mutate(older_sign=all$mc_delta[match(row,all$row)],
     older_hit=name %in% positive,newer_hit=name %in% g$name[g$lab_up]) %>%
  filter(older_hit!=newer_hit | !first)
print(head(changes[c("name","row","delta","older_sign","first","older_hit","newer_hit")]))
write_precise(changes,file.path(tables,"go_gene_changes.tsv"))
write_precise(data.frame(decile=1:10,primary=as.vector(need),alternate=as.vector(want)),
              file.path(tables,"go_deciles.tsv"))
saveRDS(list(primary=primary,alternate=alternate),file.path(tables,"go_inputs.rds"))
saveRDS(list(primary=samples,alternate=other),file.path(tables,"go_draws.rds"))
cat("Saved all gene sets, 12 draws of Entrez IDs and one independent symbol draw in",tables,"\n")
