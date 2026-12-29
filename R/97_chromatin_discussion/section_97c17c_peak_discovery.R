# 97_chromatin_discussion/section_97c17c_peak_discovery.R
# Do the peak heights support the laboratory fragment convention, and what can IgG resolve?
# Unit    One adult SEACR file or one distinct IgG track.
# Inputs  65p height comparisons for 500 sampled peaks per file, 26r track identities and 26u core areas.
# Outputs 97_chromatin_discussion/tables/{seacr_assignment,igg_files,igg_marker}.tsv.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c17c_peak_discovery.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)

peaks <- read.delim("65_histones/03_adult/tables/identity.tsv")
conventions <- c("all_dup","all_dedup","lt120_dup","lt120_dedup")
controls <- "26_igg/tables"
identities <- read.delim(file.path(controls,"identity/identical.tsv"))
areas <- read.delim(file.path(controls,"markers/genotype_markers.tsv"))
intervals <- read.delim(file.path(controls,"markers/intervals.tsv"))

# 1. Peak discovery precedes read assignment to a fixed peak list.
# Match each file to a public library using the least dispersed
# log2 ratio of reported to reconstructed summit-region height.
# Test all fragment lengths versus <120 bp, each with or without
# collapsing repeated endpoints. MAPQ 30 was a separate sensitivity.
candidates <- peaks %>% filter(where=="reg",variant %in% conventions)
best <- candidates %>% group_by(mark,sid,run) %>%
    summarise(best_sd=min(sd_log2,na.rm=TRUE),.groups="drop") %>%
    group_by(mark,sid) %>% arrange(best_sd,.by_group=TRUE) %>%
    summarise(run=first(run),gap=nth(best_sd,2)-first(best_sd),.groups="drop")
stopifnot(!anyDuplicated(best$run),all(best$gap>0))
assigned <- inner_join(candidates,best,by=c("mark","sid","run"),relationship="many-to-one")
print(filter(assigned,mark=="H2AK119ub",sid=="P56ctrl") %>%
      select(peak_file,run,variant,n,exact,median_ratio,sd_log2))

# Require the same rule to win both the dispersion and exact match
# comparisons, with median ratio within 10% of unity.
decision <- assigned %>% group_by(mark,sid,peak_file,assigned_run=run) %>%
   summarise(n=first(n),identity_sd=min(sd_log2),runner_up_gap=first(gap),
     precise=variant[which.min(sd_log2)],most_exact=variant[which.max(exact)],
     best_matches=max(exact),median_ratio=median_ratio[which.max(exact)],
     .groups="drop") %>%
   mutate(verdict=ifelse(precise==most_exact & between(median_ratio,.9,1.1),precise,"unresolved"))
print(count(decision,mark,verdict))
write_precise(decision,file.path(out,"seacr_assignment.tsv"))

# 2. IgG is a background reference. Two historical filenames
# contain 'ctrl' and 'mut'. Group identical copies before counting
# independent tracks. 26r checked both digests and byte equality.
files <- identities %>% filter(available,identical_bytes) %>%
   group_by(track,old_name=basename(path),md5,bytes) %>%
   summarise(copies=n(),.groups="drop")
stopifnot(!anyDuplicated(files$track),!anyDuplicated(files$md5))
print(files)
write_precise(files,file.path(out,"igg_files.tsv"))

# 3. Is there a deletion-like trough over the Bap1 core? Compare
# area per usable base inside the core and pooled flanks. Keeping a
# high core signal in both files undermines a genotype comparison.
# It cannot establish animal identity or Cre status.
region <- filter(intervals,marker=="Bap1")
marker <- areas %>% transmute(track,group,core=bap1_core_sum,flank=bap1_flank_sum,
       core_bp=region$length,flank_bp=region$flank,
       ratio=(core/core_bp)/(flank/flank_bp))
print(marker %>% group_by(group) %>% summarise(tracks=n(),lo=min(ratio),
      median=median(ratio),hi=max(ratio),.groups="drop"))
write_precise(marker,file.path(out,"igg_marker.tsv"))
cat("Saved adult peak assignments and separate IgG evidence in",out,"\n")

