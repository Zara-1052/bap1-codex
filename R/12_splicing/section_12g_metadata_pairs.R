# 12_splicing/section_12g_metadata_pairs.R
# Does an adult candidate change consistently across matched animals?
# Unit    One mutant minus control log2 difference in a matched metadata stratum
# Inputs  10a biology, 10e normalized genomic counts
# Outputs 12_splicing/tables/adult_candidate_pair_* and figures/12g_adult_pairs.pdf
# From research/R in cleave run   Rscript 12_splicing/section_12g_metadata_pairs.R

suppressPackageStartupMessages({library(dplyr); library(ggplot2)})
out <- "12_splicing/tables"
fig <- "12_splicing/figures"
dir.create(fig,recursive = TRUE,showWarnings = FALSE)
targets <- c("Tet1","Tet2","Tet3","Dnmt1","Dnmt3a","Dnmt3b","Bap1","Mecp2","Slc23a1",
             "Slc23a2","Slc2a1","Slc2a3","Tdg","Eomes","Hcrtr2","Grin2c","Mki67")
adult <- read.delim("10_rna/tables/public_rnaseq_biology.tsv") %>% filter(stage == "adult")
te <- read.delim("10_rna/tables/adult_te_genes.tsv")
write_tsv <- function(x,label) {
  readr::write_tsv(x,file.path(out,paste0(label,".tsv")),na = "",num_threads = 1)
  cat(sprintf("%s  %d rows\n",label,nrow(x)))
}

# 12g.1  Match exact age, sex, birth and collection dates
# There are two possible pairings at P50 and at P82. Enumerate the four
# combinations. The metadata cannot tell us whether any animals are siblings.
adult <- adult %>% arrange(age_days, sex, birth_date, collection_date, public_name)
strata <- adult %>% group_by(age_days,sex,birth_date,collection_date) %>% group_split()
pair_options <- lapply(strata, function(m) {
  controls <- sort(m$public_name[m$condition == "ctrl"])
  mutants <- sort(m$public_name[m$condition == "mut"])
  stopifnot(length(controls) == length(mutants),length(controls) %in% c(1L,2L))
  paired <- data.frame(control_sample = controls, mutant_sample = mutants, age_days = m$age_days[1])
  if (length(controls) == 1L) return(list(paired))
  list(paired, transform(paired, mutant_sample = rev(mutants)))
})
# Expand the final stratum fastest to preserve the original assignment ID.
choices <- expand.grid(rev(lapply(pair_options, seq_along)))
choices <- choices[,rev(seq_len(ncol(choices))),drop = FALSE]
pairings <- bind_rows(lapply(seq_len(nrow(choices)), function(i) {
  matched <- bind_rows(lapply(seq_along(pair_options), function(j) pair_options[[j]][[choices[i,j]]]))
  mutate(matched,assignment = i - 1L)
}))
print(pairings)
stopifnot(nrow(pairings) == 28L,!anyDuplicated(pairings[c("assignment","control_sample")]),
          !anyDuplicated(pairings[c("assignment","mutant_sample")]))

# 12g.2  Compute the differences and omit one pairing at a time
# Use unique conventional symbols only. Apply a sign test to nonzero
# differences. The interval is for the average of the seven differences.
te <- filter(te,!duplicated(gene_symbol),!duplicated(gene_symbol,fromLast = TRUE))
eligible <- filter(te,gene_symbol %in% targets) %>% select(gene_symbol, starts_with("normalized_"))
eligible <- eligible[complete.cases(eligible), ]
cat("Missing or incomplete targets",toString(setdiff(targets,eligible$gene_symbol)),"\n")
measurements <- summaries <- list()
for (gene in intersect(targets,eligible$gene_symbol)) {
  values <- unlist(eligible[eligible$gene_symbol == gene, -1],use.names = TRUE)
  names(values) <- sub("^normalized_", "", names(values))
  for (number in unique(pairings$assignment)) {
    matched <- filter(pairings,assignment == number)
    control <- values[matched$control_sample]
    mutant <- values[matched$mutant_sample]
    differences <- log2(mutant + 1) - log2(control + 1)
    average <- mean(differences)
    n <- length(differences)
    half <- qt(.975,n-1) * sd(differences) / sqrt(n)
    omitted <- vapply(seq_len(n), function(k) mean(differences[-k]),numeric(1))
    positive <- sum(differences > 0)
    negative <- sum(differences < 0)
    p <- if (positive + negative) binom.test(positive,positive+negative)$p.value else 1
    summaries[[length(summaries) + 1L]] <- data.frame(
      gene_symbol = gene, assignment = number, mean_log2_pair_difference = average,
      ci95_low = average-half, ci95_high = average+half, positive_pairs = positive,
      negative_pairs = negative, zero_pairs = n-positive-negative, sign_test_p = p,
      loo_min = min(omitted), loo_max = max(omitted))
    measurements[[length(measurements) + 1L]] <- data.frame(
      gene_symbol = gene,assignment = number,matched[c("control_sample","mutant_sample","age_days")],
      ctrl_normalized_count = control,mut_normalized_count = mutant,log2_difference = differences)
  }
}
measurements <- bind_rows(measurements)
summaries <- bind_rows(summaries)
print(filter(summaries,gene_symbol %in% c("Dnmt1","Dnmt3a","Tet3")))
write_tsv(measurements,"adult_candidate_pair_sample_counts")
write_tsv(summaries,"adult_candidate_pair_sensitivity")

# 12g.3  Show individual pairs for the first assignment only
# The line spans the four 95% interval endpoints. This envelope shows
# matching sensitivity and does not add independent observations.
plotted <- setdiff(targets,c("Tdg","Grin2c","Mki67"))
points <- measurements %>% filter(assignment == 0,gene_symbol %in% plotted) %>%
  arrange(gene_symbol,age_days,control_sample) %>%
  group_by(gene_symbol) %>%
  mutate(y = match(gene_symbol,plotted) + seq(-.19,.19,length.out = n())) %>% ungroup()
envelope <- summaries %>% filter(gene_symbol %in% plotted) %>% group_by(gene_symbol) %>%
  summarise(y = match(first(gene_symbol),plotted), estimate = first(mean_log2_pair_difference),
            low = min(ci95_low), high = max(ci95_high),.groups = "drop")
write_tsv(points,"adult_pair_plot_points")
write_tsv(envelope,"adult_pair_plot_intervals")
pair_plot <- ggplot(points,aes(log2_difference,y)) +
  geom_vline(xintercept = 0,colour = "grey60") +
  geom_segment(data = envelope,aes(x = low,xend = high,yend = y),linewidth = .55) +
  geom_point(aes(colour = factor(age_days)),size = 2.3,alpha = .9) +
  geom_point(data = envelope,aes(x = estimate),shape = 23,size = 2.8,fill = "white") +
  scale_y_reverse(breaks = seq_along(plotted),labels = plotted) +
  scale_colour_manual(values = c("#395CA3","#2B968B","#AB8A23","#CD734C","#A65595")) +
  labs(title = "Adult RNA changes across matched animals",
       subtitle = "Diamonds show means. Lines span 95% intervals across the four possible pairings.",
       x = "log2(mutant + 1) minus log2(control + 1), normalized counts",y = NULL,
       colour = "Postnatal day",caption = "Age, sex, birth and collection date matched. Litter identity is unknown.") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top",panel.grid.major.y = element_blank())
ggsave(file.path(fig,"12g_adult_pairs.pdf"),pair_plot,width = 8.7,height = 6.6,device = cairo_pdf)
