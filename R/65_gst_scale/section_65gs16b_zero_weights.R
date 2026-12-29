# 65_gst_scale/section_65gs16b_zero_weights.R
# Why did the section 75 audit lose two genes that had a reported effect?
# Unit    One gene from the historical section 59 table, plus its contributing peaks.
# Inputs  65gs16 weighted values, original MeCP2 gene cache and all February labels.
# Outputs 65_gst_scale/tables/ peak_classes.tsv.gz, source_fallback.tsv,
#         section75_rejoined.tsv.gz, class_medians.tsv, class_tests.tsv.
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_scale/section_65gs16b_zero_weights.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_scale/signal_grid.R")
original <- read_scale("weighted_gene_inputs.rds")
cache <- read.delim(file.path(lab_tables,"mecp2_gene_level_correlation.tsv"),quote="")
peak <- read_results("feb",c(key,"SYMBOL","Conc","Fold","FDR"))

# 1. The counts in the laboratory peak summary concern every
# annotated symbol. The reported medians used a smaller subset.
assigned <- peak %>% filter(!is.na(SYMBOL),nzchar(SYMBOL)) %>% group_by(SYMBOL) %>%
    summarise(n_peaks=n(),n_up=sum(FDR<threshold & Fold>0),n_down=sum(FDR<threshold & Fold<0),
              n_ns=n_peaks-n_up-n_down,mean_fold=mean(Fold),min_fdr=min(FDR),
              positive_weight=sum(is.finite(Conc) & Conc>0),.groups="drop") %>%
    mutate(gene_peak_class=case_when(n_up>0 ~ "Has UP peak(s)",n_down>0 ~ "Has DOWN peak(s) only",
                                     TRUE ~ "No significant peaks"))
print(table(assigned$gene_peak_class,assigned$positive_weight>0))
write_precise(assigned,file.path(scale_tables,"peak_classes.tsv.gz"))

# 2. The original section 59 kept the cached arithmetic mean
# whenever no positive weight existed. The later audit instead
# intersected the master with the positive-weight subset.
stopifnot(!anyDuplicated(cache$gene))
joined <- original$master %>%
   left_join(assigned,by=c("gene"="SYMBOL"),relationship="one-to-one") %>%
   left_join(cache %>% transmute(gene,cached=mecp2_mean_fold),by="gene",relationship="one-to-one") %>%
   left_join(original$all %>% transmute(gene,weighted=fold),by="gene",relationship="one-to-one") %>%
   mutate(fallback=is.na(weighted),recovered=coalesce(weighted,cached))
if (anyNA(joined$recovered)) {print(subset(joined,is.na(recovered)));stop("Missing cached value")}
fallback <- filter(joined,fallback)
print(fallback)
write_precise(fallback,file.path(scale_tables,"source_fallback.tsv"))
write_precise(joined,file.path(scale_tables,"section75_rejoined.tsv.gz"))

# 3. Repeat the plotted medians and two Wilcoxon tests before
# and after restoring both zero-weight symbols.
summaries <- tests <- list()
for (group in c("positive_weight","laboratory_fallback")) {
  d <- if(group=="positive_weight") filter(joined,!fallback) else joined
  summaries[[group]] <- d %>% group_by(gene_peak_class) %>%
        summarise(population=group,n=n(),median=median(recovered),fraction_negative=mean(recovered<0),.groups="drop")
  up <- d$recovered[d$gene_peak_class=="Has UP peak(s)"]
  for (label in c("Has DOWN peak(s) only","No significant peaks")) {
    other <- d$recovered[d$gene_peak_class==label]
    fit <- wilcox.test(up,other)
    tests[[paste(label,group)]] <- data.frame(population=group,reference=label,
          n_up=length(up),n_reference=length(other),W=unname(fit$statistic),p=fit$p.value)
  }
}
print(bind_rows(summaries))
print(bind_rows(tests))
write_precise(bind_rows(summaries),file.path(scale_tables,"class_medians.tsv"))
write_precise(bind_rows(tests),file.path(scale_tables,"class_tests.tsv"))
cat("Saved the two comparator definitions and recovered master values in",scale_tables,"\n")
