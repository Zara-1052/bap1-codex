# 97_meeting/section_97mt04_three_site_comparisons.R
# Why do the slides give two slightly different answers for the center?
# Unit: a 500 bp window with a discovery assignment, or an adult control
# H3K27ac peak with an ATAC center. Adult effects are mutant minus control.
# Inputs: 45ae and 55a control levels, 59j rematched sites, 81d common support, 82g spatial contrasts,
# 84d–e eligibility and screen measurements, 59k/l libraries.
# Outputs: tables/{read_match,window_support,window_changes,peak_screens,
# peak_comparisons,peak_eligibility}.tsv, window_members.tsv.gz and peak_members.tsv.gz.
# Working directory: research/R
# Rscript 97_meeting/section_97mt04_three_site_comparisons.R

suppressPackageStartupMessages(library(dplyr))
source("84_spatial_recount/recount_design.R")
source("55_regulatory/normal_profiles.R")
out <- "97_meeting/tables"
matching <- "59_masking/tables"
effects <- read.delim("82_spatial_matches/tables/effects.tsv.gz")
reads <- readRDS(file.path(matching,"rematch_ub_6_windows.rds"))
libraries <- read.delim(file.path(matching,"checked_libraries.tsv.gz"))
normal_gain <- 20
large <- .5
small <- .15
example <- "w11F"

# 1. HTML 8 starts with normally gaining windows (at least 20 points
# in screening controls, 55a). In 59j, positive read-based changes and
# fragment counts determine eligibility without needing a peak call.
# KR gains H3K4me3 and RING1B. Ac loses acetylation. Exclude intersections.
used <- reads %>% filter(scenario %in% c("read_only","select_older","select_young")) %>%
    mutate(assignment=paste0("w",early,adult,test_sex))
n_libraries <- libraries %>% filter(tag=="ub_6",scenario=="read_only") %>%
    summarise(n=n_distinct(run)) %>% pull(n)
stopifnot(!anyDuplicated(used[c("scenario","assignment","site")]))
full <- used %>% filter(scenario=="read_only")
# Recover the independent control change for each selected window.
grid <- regulatory_grid()
pools <- dna_pools()
screen_each <- function(rows) {
    i <- rows$site+1L
    stopifnot(all(rows$chrom==grid$chrom[i]),all(rows$start==grid$start[i]))
    assignment <- age_roles(rows$early[1],rows$adult[1],pools)
    normal <- screen_profiles(grid[i,],assignment$screen)
    rows$screen_gain <- normal$screen_adult-normal$screen_p12
    rows
}
full <- bind_rows(lapply(split(full,full$assignment),screen_each))
if (any(full$screen_gain<normal_gain)) {
    print(head(filter(full,screen_gain<normal_gain)))
    stop("Unexpected development in the screening controls")
}
print(head(select(filter(full,assignment==example),site,arm,lab_count,lab_logFC,
                  total_adult,weight)))

# Match on all dates first. Selecting with one date group and measuring
# the gain in the other tests whether matching the estimate was enough.
assignments <- used %>% group_by(scenario,arm,assignment) %>%
    summarise(n=n(),across(c(lab_logFC,young_logFC,older_logFC,total_adult),
        ~weighted.mean(.x,weight)),.groups="drop")
read_match <- assignments %>% group_by(scenario,arm) %>%
    summarise(assignments=n(),across(c(lab_logFC,young_logFC,older_logFC,total_adult),mean),
              .groups="drop") %>% mutate(available_libraries=n_libraries)
stopifnot(all(read_match$assignments==8))
print(read_match)
write_precise(read_match,file.path(out,"read_match.tsv"))

# 2. HTML 9 and slide 12 keep the old weights at sites measurable in all
# required bands. Identify precisely which observations left. Renormalize
# within arm and assignment in 81h. Store original weights here. The
# union of windows has fewer rows than
# the sum over assignments because the same site can appear repeatedly.
map <- read_panel_map()
subset_weights <- raw_windows() %>%
    left_join(select(map,row,ref),by="row",relationship="many-to-one") %>%
    transmute(arm=group,assignment,site=ref,retained_weight=weight)
members <- full %>% select(site,chrom,start,arm,assignment,weight,screen_gain,lab_logFC,total_adult) %>%
    left_join(subset_weights,by=c("arm","assignment","site"),relationship="one-to-one") %>%
    mutate(retained=!is.na(retained_weight))
lost <- members %>% filter(!retained)
print(head(lost))
stopifnot(sum(members$retained)==nrow(subset_weights))
support <- members %>% group_by(arm) %>%
    summarise(full_windows=n_distinct(site),windows=n_distinct(site[retained]),
              assignment_rows=n(),assignments=n_distinct(assignment),normal_gain=normal_gain,
              excluded_rows=sum(!retained),.groups="drop")
print(support)
write_precise(members,file.path(out,"window_members.tsv.gz"))
write_precise(support,file.path(out,"window_support.tsv"))

# The site analysis measures all bands on common coverage. Keep the
# 25 kb neighborhood separate from the two disjoint outer arms.
windows <- effects %>% filter(mask=="windows",spec=="raw_U",model=="frozen",
    comparison %in% c("KR","Ac"),zone %in% c("core","mid","outer","region"),
    outcome %in% c("adult_T","adult_M","adult_H","adult_T_ctrl","P12_T_ctrl")) %>%
    select(zone,outcome,comparison,effect) %>%
    tidyr::pivot_wider(names_from=comparison,values_from=effect) %>%
    mutate(separation=Ac-KR,width_bp=vapply(zone,function(k) 2*diff(discord_zones[[k]]),0))
print(filter(windows,zone=="core" | outcome=="adult_T"))
write_precise(windows,file.path(out,"window_changes.tsv"))

# 3. HTML 10 and slide 13 use a separate population. The covered count
# comes before the count filter. A suitable control peak can also be
# outside all four mark classes on a given date split.
support <- readRDS("84_spatial_recount/tables/limits.rds") %>%
    mutate(eligible=cg_cac & nCC>0 & nother_CA>0 & nCTC>0)
scores <- readRDS("84_spatial_recount/tables/screen_scores.rds") %>% filter(method=="depth")
excluded <- anti_join(filter(support,eligible),scores,by="row")
print(excluded)
eligibility <- support %>% mutate(depth=row %in% scores$row) %>%
    count(eligible,depth)
screen <- scores %>% semi_join(filter(support,eligible),by="row") %>%
    mutate(group=case_when(
        u>=large & a<= -large ~ "both",
        u>=large & abs(a)<small ~ "U",
        abs(u)<small & a<= -large ~ "A",
        abs(u)<small & abs(a)<small ~ "neither",
        TRUE ~ "other"))
stopifnot(!anyDuplicated(screen[c("split","row")]))
by_split <- count(screen,split,group) %>% mutate(large=large,small=small)
print(head(by_split))
write_precise(eligibility,file.path(out,"peak_eligibility.tsv"))
write_precise(by_split,file.path(out,"peak_screens.tsv"))
write_precise(screen,file.path(out,"peak_members.tsv.gz"))

# 4. The paired entries in HTML 10 compare each mark in two strata of
# the other. Subtract matched levels, keeping the four adult pairs.
selected <- effects %>% filter(mask=="main",spec=="group",model=="control",
    outcome=="adult_T",comparison %in% c("A","U","neither","both"),
    zone %in% c("core","mid","outer"))
profile <- selected %>% select(zone,comparison,F1,F2,M1,M2) %>%
    tidyr::pivot_longer(F1:M2,names_to="pair") %>%
    tidyr::pivot_wider(names_from=comparison,values_from=value) %>%
    mutate(A_vs_neither=A-neither, both_vs_U=both-U,
           U_vs_neither=U-neither, both_vs_A=both-A)
print(filter(profile,zone=="core"))
means <- profile %>% group_by(zone) %>% summarise(pairs=n(),
    across(A_vs_neither:both_vs_A,mean),.groups="drop")
print(means)
write_precise(means,file.path(out,"peak_comparisons.tsv"))
cat("Saved the three populations and their estimates in",out,"\n")
