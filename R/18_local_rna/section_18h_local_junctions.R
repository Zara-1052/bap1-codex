# 18_local_rna/section_18h_local_junctions.R
# Do the summits carry recurring, previously unannotated splice endpoints?
# Unit    One strand-specific interbase junction per site, pooled within condition
# Inputs  18b–e membership, M10 and M25 splice models, BAM junctions, sample factors
# Outputs 18_local_rna/tables/junctions_core_{annotated,pooled}.tsv.gz and junction_frequency.tsv
# From research/R in cleave run   Rscript 18_local_rna/section_18h_local_junctions.R

suppressPackageStartupMessages(library(dplyr))
source("18_local_rna/summit_groups.R")
out <- "18_local_rna/tables"
sites <- readRDS(file.path(out,"summit_sites.rds")) %>% select(-ends_with("_M10"))
meta <- read.delim(file.path(out,"sample_normalization.tsv"))
groups <- summit_groups(readRDS(file.path(out,"membership.rds")),sites)
junctions <- read.delim(file.path(out,"junctions.tsv.gz"))

# 18h.1  Include a junction when either endpoint is within 500 bp
# Strand is part of its identity. A junction in either annotation is known.
# This distance uses inclusive endpoints, unlike interval overlap.
core <- junctions %>% mutate(distance = pmin(abs(left-center),abs(right-center))) %>% filter(distance <= 500)
for (version in c("M10","M25")) {
  known <- read.delim(file.path(out,paste0("known_junctions_",version,".tsv.gz")))
  known[[version]] <- TRUE
  core <- left_join(core,known,by = c("chrom","strand","left","right"),relationship = "many-to-one")
  core[[version]][is.na(core[[version]])] <- FALSE
}
core <- core %>% mutate(known = M10 | M25) %>%
  left_join(select(meta,sample = public_name,condition,size_factor),by = "sample",relationship = "many-to-one") %>%
  mutate(norm = fragments/size_factor)
stopifnot(!anyNA(core$norm),!anyDuplicated(core[c("site_id","sample","strand","left","right")]))
print(with(core,table(M10,M25)))

# 18h.2  Require at least three fragments, three distinct ordered mate starts,
# and two contributing libraries. Identical starts in different libraries
# represent different preparations, so sum the within-library distinct counts.
pooled <- core %>% group_by(site_id,chrom,center,strand,left,right,distance,M10,M25,known,condition) %>%
  summarise(nlibs = n_distinct(sample),fragments = sum(fragments),distinct = sum(distinct),
            norm_sum = sum(norm),.groups = "drop") %>%
  tidyr::pivot_wider(names_from = condition,values_from = c(fragments,nlibs,distinct,norm_sum),values_fill = 0) %>%
  left_join(sites,by = c("site_id","chrom","center"),relationship = "many-to-one") %>%
  mutate(repeat_new_mut = !known & fragments_mut >= 3 & nlibs_mut >= 2 & distinct_mut >= 3,
         repeat_new_ctrl = !known & fragments_ctrl >= 3 & nlibs_ctrl >= 2 & distinct_ctrl >= 3)

# 18h.3  A site can have more than one novel junction
# Keep both counts and the total number of summits, including empty windows.
summaries <- list()
for (d in split(groups,list(groups$early,groups$late,groups$group),drop = TRUE)) {
  masks <- summit_subsets(d)
  for (subset in names(masks)) {
    ids <- d$site_id[masks[[subset]]]
    if (!length(ids)) next
    x <- pooled[pooled$site_id %in% ids, ]
    row <- list(early = d$early[1],late = d$late[1],group = d$group[1],subset = subset,n_sites = length(ids))
    classes <- list(all = rep(TRUE,nrow(x)),novel = !x$known,known = x$known)
    for (condition in c("ctrl","mut")) {
      raw <- x[[paste0("fragments_",condition)]]
      for (kind in names(classes)) {
        index <- raw > 0 & classes[[kind]]
        key <- paste(condition,kind,sep = "_")
        row[[paste0("n_",key,"_sites")]] <- n_distinct(x$site_id[index])
        row[[paste0("n_",key,"_local_junctions")]] <- sum(index)
        row[[paste0("raw_",key,"_junction_fragments")]] <- sum(raw[index])
      }
      repeat_support <- x[[paste0("repeat_new_",condition)]]
      other <- if (condition == "mut") x$fragments_ctrl else x$fragments_mut
      key <- paste0("n_",condition,"_repeat_novel_")
      row[[paste0(key,"sites")]] <- n_distinct(x$site_id[repeat_support])
      row[[paste0(key,"junctions")]] <- sum(repeat_support)
      row[[paste0(key,"only")]] <- n_distinct(x$site_id[repeat_support & other == 0])
    }
    summaries[[length(summaries)+1L]] <- row
  }
}
frequency <- bind_rows(summaries)
distal <- groups %>% filter(early == 1,late == 1,group == "R_gain",distal)
novel <- pooled %>% filter(site_id %in% .env$distal$site_id,!known)
print(novel %>% select(site_id,nearest_name,strand,left,right,fragments_ctrl,fragments_mut,repeat_new_mut))
cat(nrow(novel),"novel junctions in",n_distinct(novel$site_id),"of",nrow(distal),"distal gains\n")
readr::write_tsv(core,file.path(out,"junctions_core_annotated.tsv.gz"),num_threads = 1)
readr::write_tsv(pooled,file.path(out,"junctions_core_pooled.tsv.gz"),num_threads = 1)
readr::write_tsv(frequency,file.path(out,"junction_frequency.tsv"),num_threads = 1)
cat("Saved",nrow(pooled),"pooled junctions and",nrow(frequency),"frequencies to",out,"\n")
