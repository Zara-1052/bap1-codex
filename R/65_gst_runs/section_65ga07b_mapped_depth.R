# 65_gst_runs/section_65ga07b_mapped_depth.R
# How much does the agreement with mapped-read depth depend on omitting S48?
# Unit    One normalized-count column and its candidate library depth
# Inputs  65ga02 depths and 65ga07 column identities and recovered library products
# Outputs 65_gst_runs/tables/{depth_scopes,depth_positions,april_alternative}.tsv
# From research/R in mariner_env run   Rscript 65_gst_runs/section_65ga07b_mapped_depth.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_runs/input_tables.R")
products <- read_gst("scale_products.tsv")
sizes <- read_gst("library_size.tsv")
identity <- read_gst("identity_columns.tsv")
stopifnot(!anyDuplicated(products[c("table","column")]),
          identical(products[c("table","column")],identity[c("table","column")]))

# 65ga07b.1  Preserve each column of each export
# S48mut1 and P90_mut1 refer to the same identified BAM. The two
# exports normalize it separately. One version of the review used
# the range among all other columns to describe its position.
d <- products %>% left_join(select(sizes,track,short,index,batch,bam_mapped),
        by="track",relationship="many-to-one")
stopifnot(identical(d$short,identity$best_bam),all(d$libsize==d$bam_mapped),
          all(d$s48==(d$batch=="250724" & d$index==42L)))
positions <- d %>% group_by(table) %>%
  mutate(reference_mean=mean(mapped[!s48]),
    percent_from_reference=100*(mapped/reference_mean-1),
    lowest_other=min(percent_from_reference[!s48]),
    highest_other=max(percent_from_reference[!s48]),
    within_range=between(percent_from_reference,lowest_other,highest_other)) %>%
  ungroup()
print(filter(positions,s48) %>% select(table,column,percent_from_reference,lowest_other,highest_other,within_range))
write_precise(positions,file.path(run_tables,"depth_positions.tsv"))

# 65ga07b.2  Compare like with like
# The historical depth check used a population SD and excluded S48.
# Recompute with all columns, keeping that divisor convention fixed.
# The sample SD in the first audit is a separate choice.
cv <- function(x) 100*sqrt(mean((x-mean(x))^2))/mean(x)
summarize_scale <- function(d,definition) {
  d %>% group_by(table) %>% summarise(definition,columns=n(),
       mean_product=mean(mapped),population_cv_pct=cv(mapped),
       sample_cv_pct=100*sd(mapped)/mean(mapped),q15_cv_pct=cv(full_q15),
       .groups="drop")
}
scopes <- bind_rows(summarize_scale(filter(positions,!s48),"without_S48"),
                    summarize_scale(positions,"all"))
print(scopes)
write_precise(scopes,file.path(run_tables,"depth_scopes.tsv"))

# 65ga07b.3  Try the specific alternative mentioned in the review
# The first April P12 control is index 17. The matched adult control
# is index 21. Hold the adult multiplier fixed and insert each depth.
adult <- filter(positions,table=="agectrl",column=="adult_ctrl6")
stopifnot(nrow(adult)==1L,adult$index==21L)
alternative <- positions %>%
   filter(table=="agectrl",batch=="260404",index %in% c(17L,21L)) %>%
   transmute(index,library=short,assigned=index==adult$index,mapped_reads=bam_mapped,
     multiplier=adult$diffbind_factor,product=mapped_reads*multiplier,
     difference_pct=100*(product/adult$reference_mean-1))
print(alternative)
write_precise(alternative,file.path(run_tables,"april_alternative.tsv"))
cat("Saved library denominators and both S48 definitions in",run_tables,"\n")
