# 56_pilot/section_56pi07_allocate_reads.R
# If one of two calls is modified, which strand carries it?
# Unit: one observed site per mouse, plus its two expected discordance weights.
# Inputs: 56h pilot and sequence panel, 56g directional score matrix.
# Outputs: 56_pilot/tables/allocation_cells.rds and allocation_support.tsv.
# Working directory: research/R
# Rscript 56_pilot/section_56pi07_allocate_reads.R

suppressPackageStartupMessages(library(dplyr))
source("56_pilot/allocation_counts.R")
panel <- paired_panel()
pilot <- paired_calls("pilot")
rules <- sequence_groups(panel)[allocation_rules]
scores <- readRDS(file.path(direction_tables,"flank_models.rds"))$original
stopifnot(identical(dimnames(pilot)[[2]],pilot_ids),identical(colnames(scores),allocation_terms),
          qr(scores)$rank==length(allocation_terms))

# 1. Start with mouse 3139 under the first P12 selection. One call
# on each side makes high_only and low_only integer observations.
first <- allocation_sites(panel,pilot,1,"gain","12","exactly_one_each")
print(head(first))
print(table(first$plus,first$minus))
observed <- allocate_to_words(first)
word <- allocation_totals(observed$cell)
print(head(word$total[word$total[,"n"]>0,]))
print(fit_orientation(scores,word$total,TRUE))

# 2. Separate two questions. In the adjusted model forward-only
# and reverse-only are the two possible discordant outcomes. For the
# five direct comparisons, orient toward the specified preferred side.
# Keep genome-wide and chromosome-specific cells for the paired analysis.
measures <- cases <- list()
for (screen in age_screens) {
  b <- 3L-as.integer(substr(screen,2,2))
  for (group in c("gain","loss")) for (coverage in allocation_bins) for (j in pilot_pairs[[b]]) {
    sites <- allocation_sites(panel,pilot,j,group,screen,coverage)
    for (class_name in c("adjusted",allocation_rules)) {
      cells <- allocate_to_words(sites,rules[[class_name]])
      tab <- allocation_totals(cells$cell)
      if (class_name=="adjusted") {
        estimates <- lapply(0:19,function(omit) fit_orientation(scores,allocation_omit(tab,omit),omit==0))
        issue <- which(vapply(estimates,is.character,TRUE))
        calculated <- if (length(issue)) estimates[[issue[1]]] else do.call(rbind,estimates)
      } else calculated <- allocation_rates(tab)
      issue <- if (is.character(calculated)) calculated else ""
      id <- length(cases)+1L
      cases[[id]] <- data.frame(coverage,group,screen,sample=pilot_ids[j],class_name,
                         n_sites=length(cells$site),n_discordant=sum(tab$total[,c("high_only","low_only")]),issue)
      if (is.matrix(calculated)) rownames(calculated) <- c("full",autosomes)
      measures[[id]] <- list(data=cells,estimates=calculated)
    }
  }
  cat(screen,length(measures),"cumulative signed or adjusted estimates\n")
}
support <- bind_rows(cases)
print(filter(support,issue!=""))
stopifnot(!anyDuplicated(support[allocation_key]))
saveRDS(list(support=support,results=measures),file.path(pilot_folder,"allocation_cells.rds"))
write_precise(support,file.path(pilot_folder,"allocation_support.tsv"))
cat(nrow(support),"covered comparisons in",pilot_folder,"\n")
