# 97_chromatin_discussion/section_97c03_relative_enrichment.R
# Does the mutant gain H2AK119ub at active elements relative to unmarked chromatin?
# Unit    Within a library, a midpoint share or integrated coverage. Across genotypes, one contrast per date.
# Inputs  94n07 library counts under four definitions, 24a measured BigWig totals and 97c01 library offsets.
# Outputs tables/class_dates.tsv, class_changes.tsv, relative_enrichment.tsv and panel_a.tsv.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c03_relative_enrichment.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
counts <- read.delim("94_scale_review/tables/class_libraries.tsv")
signal <- read.delim("24_scale/tables/lab_scale_class_sums.tsv")
offsets <- read.delim(file.path(out,"date_offsets.tsv"))
groups <- c("active","ov_up","me3_only","quiet")
panel <- c("active","ub_other","flank","quiet_inter","quiet_genic","me3_only")

# 1. Every retained fragment has a single midpoint. The active and
# quiet classes are disjoint. A called gain can overlap either, so its
# numerator belongs to a separate overlay. Keep both the old and
# corrected start and readability rules for that overlay.
selected <- counts %>% filter(field %in% groups) %>%
      mutate(midpoint_share=n/N)
stopifnot(!anyDuplicated(selected[c("version","field","library")]),
          all(selected$midpoint_share>0),all(selected$midpoint_share<=1))
print(filter(selected,version=="both",field=="active",date==min(date)) %>%
        select(library,genotype,n,N,midpoint_share))
delta <- function(x,genotype) {
  mean(log2(x[genotype=="mut"]))-mean(log2(x[genotype=="ctrl"]))
}
by_date <- selected %>% group_by(version,field,date) %>%
  summarise(depth=delta(midpoint_share,genotype),.groups="drop") %>%
  left_join(select(offsets,date,offset),by="date",relationship="many-to-one") %>%
  mutate(shifted_midpoint=depth+offset)
stopifnot(!anyNA(by_date))
changes <- by_date %>% group_by(version,field) %>%
  summarise(dates=n(),positive_depth=sum(depth>0),positive_shifted=sum(shifted_midpoint>0),
        depth=mean(depth),shifted_midpoint=mean(shifted_midpoint),.groups="drop")
print(filter(changes,version=="historical"))

# 2. Why does the relative comparison survive rescaling? Conditioning
# on one library cancels its normalization factor and total count.
# Show this equality separately for each date.
active <- selected %>% filter(field=="active") %>%
   select(version,library,date,genotype,active=n,N)
quiet <- selected %>% filter(field=="quiet") %>% select(version,library,quiet=n)
unmatched <- anti_join(active,quiet,by=c("version","library"))
paired <- inner_join(active,quiet,by=c("version","library"),relationship="one-to-one")
stopifnot(nrow(unmatched)==0L,nrow(paired)==nrow(quiet))
relative <- paired %>% group_by(version,date) %>%
    summarise(active_vs_quiet=delta(active/quiet,genotype),
              positive=active_vs_quiet>0,.groups="drop")
differences <- by_date %>% select(version,field,date,depth,shifted_midpoint) %>%
    tidyr::pivot_wider(names_from=field,values_from=c(depth,shifted_midpoint)) %>%
    mutate(domain_vs_quiet=depth_me3_only-depth_quiet,
           shifted_active_vs_quiet=shifted_midpoint_active-shifted_midpoint_quiet)
relative <- left_join(relative,differences,by=c("version","date"),relationship="one-to-one")
stopifnot(max(abs(relative$active_vs_quiet-relative$shifted_active_vs_quiet))<1e-12)
print(relative %>% filter(version=="both") %>%
      select(date,active_vs_quiet,domain_vs_quiet))
v <- filter(relative,version=="both")$active_vs_quiet
cat(sprintf("Relative enrichment %+.6f log2 or %+.2f%% across %d dates\n",
             mean(v),100*(2^mean(v)-1),length(v)))

# 3. The left panel of slide 20 instead uses measured track coverage.
# A long fragment contributes to many bins. The orange points compare
# arithmetic means of intensities. Blue points average log shares of
# each library. A single offset need not reproduce both operations.
figure_data <- signal %>%
    tidyr::pivot_longer(all_of(panel),names_to="class",values_to="integrated") %>%
    mutate(genotype=tolower(genotype)) %>%
    group_by(class,date) %>%
    summarise(percentile=log2(mean(integrated[genotype=="mut"])/
                               mean(integrated[genotype=="ctrl"])),
              coverage_share=delta(integrated/readable,genotype),
              .groups="drop") %>%
    group_by(class) %>%
    mutate(percentile_bar=mean(percentile),depth_bar=mean(coverage_share)) %>% ungroup()
print(filter(figure_data,class=="active"))
write_precise(by_date,file.path(out,"class_dates.tsv"))
write_precise(changes,file.path(out,"class_changes.tsv"))
write_precise(relative,file.path(out,"relative_enrichment.tsv"))
write_precise(figure_data,file.path(out,"panel_a.tsv"))
cat("Saved the class estimates and",nrow(figure_data)*2,"plotted date values in",out,"\n")
