# 97_chromatin_discussion/section_97c08_benchmark.R
# What proportion of a calibrated H2AK119ub increase does the percentile rule recover?
# Unit    One empty-vector ESC library, then one knockout versus wild type submission pair.
# Inputs  27_esc/tables/calibration and 24_normalization/tables, including original and revised offsets.
# Outputs 97_chromatin_discussion/tables/esc_{libraries,ratios,methods,score,extra_widths}.tsv.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c08_benchmark.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)

base <- "24_normalization/tables"
current <- "23_peak_coordinates/tables/24_normalization/exact"
calibration <- read.delim("27_esc/tables/calibration/conway_ev_scales.tsv")
mark_id <- "H2AK119ub"
signals <- function(name) read.delim(file.path(base,paste0(name,".tsv")),check.names=FALSE)
candidate <- bind_rows(signals("library_scales"),signals("library_scales_k36"))
percentile <- bind_rows(signals("lab_percentile"),signals("lab_percentile_k36"))

# 1. A submission pair reuses the genotype-specific input for the
# fly correction. N counts mouse fragments with readable midpoints.
# The 99th percentile uses fragment coverage in 50 bp bins instead.
esc <- candidate %>% filter(system=="esc") %>%
    select(mark,name,unit,genotype,N) %>%
    left_join(select(percentile,name,p99_cov,kept_bins,frac_bins_at_p99),by="name",
              relationship="one-to-one") %>%
    left_join(select(calibration,title,gsm,rep,cell,input_gsm,fly_only),by=c("name"="title"),
              relationship="one-to-one")
input <- subset(calibration,mark=="input") %>%
    transmute(input_gsm=gsm,input_cell=cell,fly_input=fly_only,mouse_input=mouse_only)
libraries <- esc %>% left_join(input,by="input_gsm",relationship="many-to-one") %>%
    mutate(rx_factor=1e6*fly_input/(as.double(fly_only)*mouse_input),
           calibrated=log2(N*rx_factor),lab_fragments=log2(N)-log2(p99_cov),depth=log2(N))
stopifnot(!anyNA(libraries),all(libraries$input_cell==libraries$cell),
    all(libraries$unit==paste0("pair",libraries$rep)),
    all((libraries$genotype=="ctrl")== (libraries$cell=="vec_wt")),
    all(with(libraries,table(mark,unit,genotype))==1))
ub <- subset(libraries,mark==mark_id)
print(ub[,c("unit","genotype","N","p99_cov","fly_input","fly_only","calibrated","lab_fragments")])
write_precise(libraries,file.path(out,"esc_libraries.tsv"))

# 2. Take mutant minus control for each pair. The numerator and
# denominator in the reported percentage are BOTH log2 changes.
# When all p99s equal three the only change comes from the number
# of readable fragments. This is an uninformative coverage anchor.
pairs <- libraries %>% group_by(mark,unit) %>%
    summarise(calibrated=calibrated[genotype=="mut"]-calibrated[genotype=="ctrl"],
              percentile=lab_fragments[genotype=="mut"]-lab_fragments[genotype=="ctrl"],
              depth_difference=depth[genotype=="mut"]-depth[genotype=="ctrl"],
              same_percentile=n_distinct(p99_cov)==1,.groups="drop") %>%
    mutate(error=percentile-calibrated,
           percent_log2=ifelse(mark==mark_id,100*percentile/calibrated,NA_real_),
           percent_linear_excess=ifelse(mark==mark_id,100*(2^percentile-1)/(2^calibrated-1),NA_real_))
print(pairs)
write_precise(pairs,file.path(out,"esc_ratios.tsv"))

# 3. The nine method families have different variants in the two
# tissues. M2a uses the actual adult plots. M2b applies a similar
# rule to aligned fragments. IgG shapes in adult M8 give way to
# input shapes in ESC. List the denominators for each separately.
adult <- signals("genotype_offsets_summary") %>% filter(system=="adult",mark==mark_id)
benchmark <- signals("esc_benchmark") %>% filter(mark==mark_id,method!="a_true")
both <- sort(union(adult$method,benchmark$method))
methods <- data.frame(method=both,family=substr(both,1,2),adult=both %in% adult$method,
                      esc=both %in% benchmark$method)
print(addmargins(with(methods,table(adult,esc))))
print(with(methods,table(family,esc)))
write_precise(methods,file.path(out,"esc_methods.tsv"))

# 4. Check how close each candidate estimate comes to calibration
# for H2AK119ub. Keep other marks visible, including the near-null
# H3K36me2, where dividing by the target would be unstable.
score <- function(folder,version) {
  a <- read.delim(file.path(folder,"esc_benchmark.tsv"))
  b <- read.delim(file.path(folder,"esc_null_control_k36.tsv"))
  bind_rows(a,b) %>% filter(method!="a_true") %>%
    select(mark,method,unit,S) %>%
    left_join(select(pairs,mark,unit,calibrated),by=c("mark","unit"),relationship="many-to-one") %>%
    mutate(version=version,error=S-calibrated,
           percent_log2=ifelse(mark==mark_id,100*S/calibrated,NA_real_))
}
scores <- bind_rows(score(base,"as_reported"),score(current,"updated"))
print(scores %>% filter(mark==mark_id) %>% group_by(version,unit) %>%
      summarise(methods=sum(is.finite(S)),highest=max(S),recovered=max(percent_log2),
                gap=first(calibrated)-highest,.groups="drop"))
write_precise(scores,file.path(out,"esc_score.tsv"))

# A separate window-width sensitivity repeats one method. Count
# ChIPseqSpikeInFree once in the family list even with three widths.
width <- function(path,version) {
  read.delim(path) %>% filter(system=="esc") %>%
    select(mark,unit,bin,S,all_pass) %>%
    left_join(select(pairs,mark,unit,calibrated),by=c("mark","unit"),relationship="many-to-one") %>%
    mutate(version=version,error=S-calibrated,
           percent_log2=ifelse(mark==mark_id,100*S/calibrated,NA_real_))
}
widths <- bind_rows(width(file.path(base,"csif_binsize_offsets.tsv"),"as_reported"),
                    width(file.path(base,"corrected/csif_binsize_offsets.tsv"),"updated"))
print(filter(widths,mark==mark_id))
write_precise(widths,file.path(out,"esc_extra_widths.tsv"))
cat("Saved paired ESC offsets and recovery percentages in",out,"\n")
