# 97_chromatin_discussion/section_97c06_regional_calls.R
# How many H2AK119ub decreases survive equalizing track totals?
# Unit    A tested H3K27me3 region or protein-coding interval under each scale.
# Inputs  29pm10 fitted values and adjusted p values from six adult libraries per genotype.
# Outputs tables/regional_decisions.tsv.gz, regional_calls.tsv, transition_counts.tsv, attenuation.tsv and constant_offset.tsv.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c06_regional_calls.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
folder <- "29_parmar_method/tables/fits"
panels <- c("me3late","pcgenes")
scales <- c("percentile (lab tracks)","depth (equal track total)")
threshold <- .05
offset <- -.276

# 1. Preserve each counted interval. Repeated coordinates in 29pm10
# have unique keys, and a missing adjusted p value remains untested.
# The displayed effect uses the ratio of arithmetic means. The test
# uses a separate coefficient from limma on log-transformed intensities.
read_panel <- function(panel) {
  rows <- read.delim(file.path(folder,paste0(panel,"_region_results.tsv.gz")),check.names=FALSE)
  rows %>% filter(scale %in% scales) %>%
    transmute(panel,region,scale=ifelse(scale==scales[1],"percentile","equal_total"),
              n_zero,displayed=FC_ratio_of_means,coefficient=limma_logFC,p=P.Value,adjusted=adj.P.Val,
              decision=case_when(is.na(adjusted) ~ "untested",
                        adjusted>=threshold ~ "no call",displayed<0 ~ "down",
                        displayed>0 ~ "up",TRUE ~ "tie"))
}
me3 <- read_panel(panels[1])
genes <- read_panel(panels[2])
print(me3[me3$region==me3$region[1],])
rows <- bind_rows(me3,genes)
stopifnot(!anyDuplicated(rows[c("panel","region","scale")]))
summary <- rows %>% group_by(panel,scale) %>%
  summarise(intervals=n(),tested=sum(!is.na(adjusted)),
            down=sum(decision=="down"),up=sum(decision=="up"),
            median_log2FC=median(displayed,na.rm=TRUE),
            median_coefficient=median(coefficient,na.rm=TRUE),.groups="drop")
print(as.data.frame(summary))

# 2. Count individual transitions. A fall in net calls would not
# distinguish reversals from loss of significance.
initial <- filter(rows,scale=="percentile")
rescaled <- filter(rows,scale=="equal_total")
key <- c("panel","region")
missing <- anti_join(initial,rescaled,by=key)
stopifnot(nrow(missing)==0,nrow(initial)==nrow(rescaled))
compare <- inner_join(initial,rescaled,by=key,relationship="one-to-one",suffix=c("_old","_new"))
changes <- compare %>% count(panel,decision_old,decision_new,name="regions")
print(changes)
attenuation <- summary %>% select(panel,scale,down,up,median_log2FC) %>%
    tidyr::pivot_wider(names_from=scale,values_from=c(down,up,median_log2FC)) %>%
    mutate(fewer_down=down_percentile-down_equal_total,
           percent_fewer=100*fewer_down/down_percentile,
           percent_smaller_median=100*(1-abs(median_log2FC_equal_total/median_log2FC_percentile)))
print(attenuation)

# 3. For any fixed gene set a constant added to log effects disappears
# on centering. Hence their correlation with any fixed nonconstant RNA
# vector is unchanged. Test the identity on the finite gene effects.
# This algebra does not imply that changing a model or testing threshold
# preserves the selected genes. The arithmetic mean ratio and fits with
# omitted zero observations need not change by the same constant.
finite <- compare %>% filter(panel=="pcgenes",is.finite(coefficient_old),is.finite(coefficient_new))
center <- function(x) x-mean(x)
centered <- center(finite$coefficient_old)
with_offset <- center(finite$coefficient_old+offset)
stopifnot(max(abs(centered-with_offset))<1e-12)
proof <- finite %>% mutate(any_zero=n_zero_old>0,
     centering_error=abs(centered-with_offset),fitted_shift=coefficient_new-coefficient_old) %>%
     group_by(any_zero) %>% summarise(intervals=n(),offset=offset,
       max_centering_error=max(centering_error),min_shift=min(fitted_shift),
       max_shift=max(fitted_shift),.groups="drop")
print(proof)
write_precise(rows,file.path(out,"regional_decisions.tsv.gz"))
write_precise(summary,file.path(out,"regional_calls.tsv"))
write_precise(changes,file.path(out,"transition_counts.tsv"))
write_precise(attenuation,file.path(out,"attenuation.tsv"))
write_precise(proof,file.path(out,"constant_offset.tsv"))
cat("Saved",nrow(compare),"paired interval records and call transitions in",out,"\n")
