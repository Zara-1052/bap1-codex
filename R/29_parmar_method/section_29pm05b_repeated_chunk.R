# 29_parmar_method/section_29pm05b_repeated_chunk.R
# Why do 480 matrix rows contribute only 120 comparisons?
# Unit    A sampled interval on one of the twelve adult H2AK119ub tracks.
# Inputs  29pm02 validation matrix tallies and 29pm03 exact bin sums from the laboratory BigWigs.
# Outputs 29_parmar_method/tables/validation_{cells,summary}.tsv.
# From research/R in mariner_env run
# Rscript 29_parmar_method/section_29pm05b_repeated_chunk.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "29_parmar_method/tables"
matrix_data <- read.delim(file.path(out,"matrix_tallies.tsv.gz"))
cohort <- read.delim(file.path(out,"libraries.tsv"))
panels <- c("me3late","pcgenes")
key <- c("chrom","start","end","lib")
suffix <- "_parmar_sums.tsv.gz"

# 1. The historical tally expected four input chunks. For this
# validation, three filenames pointed to the same first chunk.
# Repeat the actual 120-row table four times, then select its first
# quarter before joining. Keep the other copies out of the denominator.
validation <- matrix_data %>% filter(panel=="validation") %>%
  select(all_of(key),correct) %>% tidyr::pivot_wider(names_from=lib,values_from=correct)
stopifnot(setequal(names(validation),c(key[1:3],cohort$lib)),!anyNA(validation))
chunks <- bind_rows(rep(list(validation),4),.id="chunk")
first <- head(chunks,nrow(chunks)%/%4L)
print(table(chunks$chunk))
stopifnot(identical(first$chunk,rep("1",nrow(validation))))
cells <- first %>% select(-chunk) %>% tidyr::pivot_longer(all_of(cohort$lib),
          names_to="lib",values_to="matrix_sum")

# 2. The independent calculation starts from base coverage in 29pm03.
# Keep both ends in the key. Untested, empty and duplicate coordinates
# are visible before matching. Each selected cell must match once.
read_region <- function(panel) {
  values <- read.delim(file.path(out,paste0(panel,suffix)))
  values %>% tidyr::pivot_longer(starts_with("H2AK119ub"),names_to="track",
       values_to="precise") %>% mutate(lib=sub("^H2AK119ub","",track))
}
raw <- bind_rows(lapply(panels,read_region))
candidates <- semi_join(raw,cells,by=key)
unmatched <- anti_join(cells,candidates,by=key)
if(nrow(unmatched)) {print(unmatched[1,]);stop("No exact validation key")}
joined <- left_join(cells,candidates,by=key,relationship="one-to-one") %>%
    mutate(relative=abs(matrix_sum-precise)/pmax(precise,1e-12))
print(head(arrange(joined,desc(relative))))
report <- data.frame(chunks=n_distinct(chunks$chunk),repeated_rows=nrow(chunks),
    matrix_regions=nrow(first),fast_regions=nrow(unique(candidates[key[1:3]])),
    matched_regions=nrow(unique(joined[key[1:3]])),cells=nrow(joined),
    maximum=max(joined$relative),median=median(joined$relative))
print(report)
write_precise(joined,file.path(out,"validation_cells.tsv"))
write_precise(report,file.path(out,"validation_summary.tsv"))
cat("Saved validation coordinates and comparison totals in",out,"\n")

