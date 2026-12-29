# 96_matched_centers/section_96mc02_cac_and_width.R
# Does restricting the probe comparison to exactly 401 bp change its direction?
# Unit: an adult MeCP2–GST window outside the Cre region, with a paired
# group estimate for CAC. The probe is separate from endogenous occupancy.
# Inputs: 66l4 measured widths and matched CAC sums.
# Outputs: tables/probe_width.tsv, wider_calls.tsv, probe_members.tsv.gz.
# Working directory: research/R
# Rscript 96_matched_centers/section_96mc02_cac_and_width.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "96_matched_centers/tables"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
file <- "66_noncg/tables/GST401_inputs.rds"
cutoff <- 1e-6
measurements <- as.data.frame(readRDS(file))

# 1. The legacy name GST401 does not guarantee a width. Recompute each
# span and average over the same measured CAC positions in both groups.
windows <- measurements %>%
    transmute(row,chr,start,end,group, width = end-start, reference_cg = nref_200,
              sites = CAC_n, control = CAC_ctrl, mutant = CAC_mut,
              points = if_else(sites > 0, 100*(mutant-control)/sites, NA_real_),
              direction = case_when(is.na(points) ~ "missing", points > cutoff ~ "increase",
                                    points < -cutoff ~ "decrease", TRUE ~ "tie"))
stopifnot(!anyDuplicated(windows$row),all(windows$width==measurements$width))
wider <- windows %>% filter(width != 401L, group %in% c("up","down"))
print(wider %>% select(row,chr,start,end,width,group,sites,points))
write_precise(wider,file.path(out,"wider_calls.tsv"))
write_precise(windows,file.path(out,"probe_members.tsv.gz"))

# 2. The historical count used all submitted widths. Keep that calculation
# and repeat at exactly 401 bp. A third comparison excludes reference CpGs
# within those fixed windows. No substitution for missing CAC measurements.
groups <- list(noncre = windows, exact401 = filter(windows,width==401L),
               noCG = filter(windows,width==401L,reference_cg==0L))
prevalence <- function(x) {
    x %>% group_by(group) %>% summarise(
        n_input = n(), n_with_sites = sum(sites>0), n_sites = sum(sites),
        n_increase = sum(direction == "increase"), n_decrease = sum(direction == "decrease"),
        n_within = sum(direction == "tie"), .groups = "drop") %>%
        mutate(increase_pct = 100 * n_increase/n_with_sites, decrease_pct = 100*n_decrease/n_with_sites)
}
comparison <- bind_rows(lapply(groups,prevalence),.id = "subset")
print(filter(comparison, group != "invariant") %>%
    select(subset, group, n_with_sites, n_increase, n_decrease, increase_pct, decrease_pct))
stopifnot(all(with(comparison,n_increase+n_decrease+n_within==n_with_sites)))
write_precise(comparison,file.path(out,"probe_width.tsv"))
cat("Saved the three width comparisons under", out, "\n")
