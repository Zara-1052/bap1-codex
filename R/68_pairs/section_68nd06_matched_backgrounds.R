# 68_pairs/section_68nd06_matched_backgrounds.R
# Are strand slopes different at high and low H if total and context are comparable?
# Unit: one chromosome omission, independent lab-defined background and external mouse.
# Inputs: 68nd05 oriented word counts and chromosome totals.
# Outputs: tables/quality_omissions.tsv.gz and background_weights.tsv.gz.
# Working directory: research/R
# Rscript 68_pairs/section_68nd06_matched_backgrounds.R

source("68_pairs/balanced_backgrounds.R")
profile <- read_preferences()
total <- readRDS(file.path(pair_tables,"quality_cells.rds"))
stopifnot(identical(total$words,profile$words))
total$words <- NULL
folder <- "68_pairs/backgrounds"

# 1. Record the exact common weight for each of 4,096 words in
# each of the six total-modification bands starting at 70 percent.
low <- total$cells[,,"lowH","n"]
high <- total$cells[,,"highH","n"]
weights <- data.frame(word=rep(profile$words,6),T_lower=rep(seq(70,95,5),each=4096),
            low=as.vector(low),high=as.vector(high),shared=as.vector(pmin(low,high)))
print(colSums(weights[3:5]))
write_precise(weights,file.path(pair_tables,"background_weights.tsv.gz"))

# 2. Omitting a chromosome may remove one partner. Rematch all
# strata after each deletion before estimating any slope or gap.
rows <- list()
for (omit in c("all",autosomes)) {
  data <- if (omit=="all") total else {
    by_chr <- readRDS(file.path(folder,paste0(omit,".rds")))
    Map("-",total,by_chr)
  }
  groups <- background_sets(data)
  for (label in names(groups)) {
    result <- background_effects(groups[[label]],profile)
    rows[[length(rows)+1L]] <- data.frame(omit,background=label,result)
  }
}
results <- dplyr::bind_rows(rows)
print(subset(results,omit=="all" & sample=="reference",select=c(background,n,motifs,lab_T,lab_H)))
write_precise(results,file.path(pair_tables,"quality_omissions.tsv.gz"))
cat("Saved",nrow(results),"estimates by omission and background in",pair_tables,"\n")
