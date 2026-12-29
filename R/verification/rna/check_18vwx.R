# From research/R in cleave run   Rscript verification/rna/check_18vwx.R
suppressPackageStartupMessages(library(dplyr))
source("verification/rna/local_checks.R")
read_ref <- function(file) read.delim(file.path(ref,file),check.names = FALSE)
plot_data <- function(name) read.delim(file.path(out,paste0("plot_",name,".tsv")),check.names = FALSE)
checks <- list()
compare_plot <- function(name,d,key,fit = FALSE) {
  a <- plot_data(name)
  stopifnot(all(names(d) %in% names(a)))
  tolerance <- if (fit) 1e-9 else 1e-12
  checks[[name]] <<- compare_sheet(a[names(d)],d,name,key,atol = tolerance,rtol = tolerance,
                                   signed = c("signed_depth","effect","lo","hi","delta"))
}
# 18v. Rebuild the points, count fractions and signed curves from the archive.
checks$summit_profiles <- local_sheet("summit_profiles.tsv.gz",c("group","subset","sample","strand","start"))
profiles <- read_ref("summit_profiles.tsv.gz") %>%
   filter(group == "R_gain",subset %in% c("distal","distal_intergenic")) %>%
   group_by(subset,condition,strand,start) %>% summarise(depth = mean(depth),n = first(n),.groups = "drop") %>%
   mutate(kb = (start+125)/1000,signed_depth = case_when(strand == "-" ~ -depth,TRUE ~ depth))
compare_plot("summit_profiles",profiles,c("subset","condition","strand","start"))
sets <- c("all","distal","distal_k4_strict","distal_intergenic_2kb")
effects <- read_ref("effects.tsv.gz") %>% filter(early == 1,late == 1,group == "R_gain",normalization == "size_factor",
                 subset %in% sets,metric %in% c("total_core_logmean","focal_log")) %>%
  mutate(y = match(subset,rev(sets)) + ifelse(metric == "focal_log",-.15,.15))
compare_plot("summit_effects",effects,c("subset","metric"))
bars <- function(d,n,feature,subsets) {
  tab <- list()
  for (i in 1:4) {
    j <- if (i <= 2) 1 else 2
    row <- d[d$subset == subsets[j], ]
    condition <- if (i %% 2) "ctrl" else "mut"
    prefix <- paste("n",condition,feature,sep = "_")
    any <- row[[paste0(prefix,"_any")]]
    repeat_count <- row[[paste0(prefix,"_5in3")]]
    size <- row[[n]]
    counts <- c(size-any,any-repeat_count,repeat_count)
    tab[[i]] <- data.frame(subset = subsets[j],condition,y = 5-i,n = size,tier = c("zero","sparse","repeat"),
       number = counts,left = c(0,head(cumsum(counts),2))/size,right = cumsum(counts)/size)
  }
  bind_rows(tab)
}
summit <- read_ref("detection.tsv") %>% filter(early == 1,late == 1,group == "R_gain")
compare_plot("summit_detection",bars(summit,"n_sites","total",sets[c(2,4)]),c("y","tier"))

# 18w. Verify every library point, interval, count and signed-DNA fraction.
flags <- c("both","k4_alone","ring_alone","neither","ac_loss")
main <- function(q) q %>% filter(split == 11,subset == "distal_outside_ring",normalization == "size_factor",
                 unit == "tile",flag %in% flags,metric == "frag_logmean") %>%
  mutate(y = match(flag,rev(flags))+ifelse(direction == "loss",-.14,.14))
compare_plot("tile_effects",main(read_ref("tile_effects.tsv.gz")),c("flag","direction"))
key <- read_ref("sample_normalization.tsv")
pairs <- main(read_ref("tile_libraries.tsv.gz"))
pairs$pair <- key$pair[match(pairs$sample,key$public_name)]
pairs$condition <- key$condition[match(pairs$sample,key$public_name)]
pairs <- pairs %>% select(flag,direction,y,pair,condition,value) %>%
  tidyr::pivot_wider(names_from = condition,values_from = value) %>%
  transmute(flag,direction,pair,y,delta = mut-ctrl)
compare_plot("tile_pairs",pairs,c("flag","direction","pair"))
metrics <- c("frag_logmean","focal_log","outward_log")
adjusted <- read_ref("tile_balanced_effects.tsv.gz") %>%
  filter(split == 11,subset == "distal_outside_ring",contrast == "both_minus_neither",design == "add_control_RNA",
         group == "both_minus_neither",metric %in% metrics) %>%
  mutate(y = match(metric,rev(metrics))+ifelse(direction == "loss",-.14,.14))
compare_plot("tile_adjusted",adjusted,c("metric","direction"),fit = TRUE)
sets <- c("distal_outside_ring","distal_outside_ring_intergenic_2kb")
tile <- read_ref("tile_detection.tsv.gz") %>% filter(split == 11,direction == "gain",flag == "both")
compare_plot("tile_detection",bars(tile,"n","frag",sets),c("y","tier"))
dna <- read_ref("tile_DNA_by_RNA.tsv.gz") %>% filter(split == 11,direction == "gain",flag == "both",
         selection == "zero_both",weighting == "tile",subset %in% sets,metric != "mean_difference") %>%
  mutate(y = match(subset,rev(sets))+.14*((metric == "mean_DNA_selected")-(metric == "mean_DNA_others")))
compare_plot("tile_DNA",dna,c("subset","metric"))

# 18x. Compare every profile point, clipped exon, mean and displayed case.
ids <- c("w30673","w96430","w15599","w27403")
cases <- read_ref("tile_cases.tsv.gz") %>% filter(site_id %in% ids) %>%
  select(site_id,chrom,start,end,center,ctrl_frag_raw,mut_frag_raw,total_adult11)
compare_plot("case_labels",cases,"site_id")
observations <- read_ref("tile_case_profiles.tsv.gz") %>% filter(site_id %in% ids,start >= -2500,end <= 2500) %>%
  mutate(kb = (start+end)/2000,signed_depth = scaled_depth*ifelse(strand == "+",1,-1))
compare_plot("case_libraries",observations,c("site_id","sample","strand","start"))
avg <- observations %>% group_by(site_id,strand,condition,kb) %>%
  summarise(mean_depth = sum(signed_depth)/7,n_libraries = n_distinct(sample),.groups = "drop")
compare_plot("case_curves",avg,c("site_id","condition","strand","kb"))
exons <- read_ref("tile_case_annotation_M25.tsv.gz") %>% filter(kind == "exon")
parts <- lapply(seq_len(nrow(cases)),function(i) {
  site <- cases[i, ]
  z <- exons[exons$chrom == site$chrom & exons$end > site$center-2500 & exons$start < site$center+2500, ]
  if (!nrow(z)) return(NULL)
  transform(z,site_id = site$site_id,center = site$center,
            left_kb = (pmax(start,site$center-2500)-site$center)/1000,
            right_kb = (pmin(end,site$center+2500)-site$center)/1000)
})
compare_plot("case_exons",bind_rows(parts),c("site_id","transcript_id","start","end"))
write_checks(do.call(rbind,checks),file.path(v,"18vwx.tsv"))
