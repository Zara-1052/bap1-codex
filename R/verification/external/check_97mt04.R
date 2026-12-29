# Rscript verification/external/check_97mt04.R
# The read check has 11 significant digits and the spatial table has
# eight. Pair those printing limits with the earlier unrounded estimates
# in 59kl and 82fg. Exact membership, split assignment and printed values.
library(dplyr)
source("verification/external/meeting_words.R")
read_match <- table97("read_match")
full <- subset(read_match,scenario=="read_only")
screen <- read.delim("97_meeting/tables/peak_members.tsv.gz")
source("80_discordance/intervals.R")
windows <- read.delim("97_meeting/tables/window_members.tsv.gz")
support <- table97("window_support")
shifts <- table97("window_changes")
peak <- table97("peak_comparisons")
scores <- table97("peak_screens")
depth <- table97("peak_eligibility")
stopifnot(all(windows$weight[windows$retained]==windows$retained_weight[windows$retained]),
    all(windows$screen_gain>=unique(support$normal_gain)),all(support$assignments==8L))
before <- read.delim("../investigations/masking/results/checked_estimates.tsv.gz")
pairs <- read_match %>% tidyr::pivot_longer(c(lab_logFC,young_logFC,older_logFC,total_adult),
        names_to="term",values_to="recomputed") %>%
    left_join(filter(before,tag=="ub_6",adjustment=="original"),
        by=c("scenario","arm","term"),relationship="one-to-one") %>%
    transmute(role="read match",contrast=paste(scenario,arm,term),
        recomputed,value,limit=2e-11+5.02e-11*abs(value))
assigned <- readRDS("84_spatial_recount/tables/classified.rds") %>%
    filter(rule=="group",method=="depth")
labels <- left_join(screen,select(assigned,split,row,original=group),by=c("split","row"),relationship="one-to-one")
stopifnot(nrow(assigned)==nrow(screen),all(labels$group==labels$original))
cat("Compared",nrow(screen),"screen labels, with",nrow(windows),"weighted site assignments\n")
original <- read.delim("../investigations/discordance/results/effects.tsv.gz")
A <- shifts %>% tidyr::pivot_longer(c(Ac,KR),names_to="comparison",values_to="recomputed") %>%
    left_join(filter(original,mask=="windows",spec=="raw_U",model=="frozen"),
        by=c("zone","outcome","comparison"),relationship="one-to-one")
B <- peak %>% tidyr::pivot_longer(A_vs_neither:both_vs_A,names_to="comparison",values_to="recomputed") %>%
    left_join(filter(original,mask=="main",spec=="group",model=="control",outcome=="adult_T"),
        by=c("zone","comparison"),relationship="one-to-one")
spatial <- bind_rows(A,B) %>%
    transmute(role="multi-band mask",contrast=paste(zone,comparison,outcome),
        recomputed,value=effect,limit=1e-10+5.01e-8*abs(effect))
check <- bind_rows(pairs,spatial) %>% mutate(difference=recomputed-value)
write_precise(check,"verification/external/97mt04_differences.tsv")
print(check %>% group_by(role) %>% summarise(n=n(),maximum=max(abs(difference))))
stopifnot(!anyNA(check),all(abs(check$difference)<=check$limit))
ac <- function(x) x$arm=="Ac"
kr <- function(x) x$arm=="KR"
kc <- subset(read_match,scenario=="select_older")
at <- function(band,mark="adult_T") subset(shifts,zone==band & outcome==mark)
core <- at("core")
outer <- at("outer")
region <- at("region")
central <- subset(peak,zone=="core")
mid <- subset(peak,zone=="mid")
registered <- sum(depth$n[depth$eligible])
u <- read.delim("84_spatial_recount/figures/ub_changes.tsv")
k <- support$windows[kr(support)]
a <- support$windows[ac(support)]
aa <- function(...) release(12,...)
bb <- function(...) release(13,...)
rows <- bind_rows(
    html(8,"p 1","adult libraries","12",unique(full$available_libraries)),
    html(8,"p 2","Ub, KR","+0.754",full$lab_logFC[kr(full)]),
    html(8,"p 2","Ub, Ac","+0.754",full$lab_logFC[ac(full)]),
    html(8,"p 2","total, KR","−7.46",full$total_adult[kr(full)]),
    html(8,"p 2","total, Ac","+7.36",full$total_adult[ac(full)]),
    html(8,"p 3","total separation","14.82",diff(range(full$total_adult))),
    html(8,"p 3","held young Ub difference","0.130",diff(range(kc$young_logFC))),
    html(9,"p 1","center loss","7.52",-core$KR),
    html(9,"p 1","outer gain","1.24",outer$KR),
    html(9,"p 2","kb","25",region$width_bp/1000),html(9,"p 2","regional mean","+0.27",region$KR),
    html(9,"p 2","central gain","7.29",core$Ac),
    html(9,"p 3","5mCG","14.01",at("core","adult_M")$separation),
    html(9,"p 3","total","14.81",core$separation),
    html(10,"th 1","covered","13,221",registered),
    html(10,"td 2","A only","+3.45",central$A_vs_neither),
    html(10,"td 2","both vs U","+3.51",central$both_vs_U),
    html(10,"td 5","U only","−0.33",central$U_vs_neither),
    html(10,"td 5","both vs A","−0.26",central$both_vs_A),
    html(10,"td 6","U only flanks","+1.17",mid$U_vs_neither),
    html(10,"td 6","both vs A flanks","+1.21",mid$both_vs_A),
    claim("layout",12,"Comparison","KR measured Ub","+0.75",u$assignment_mean[u$group=="KR"]),
    claim("layout",12,"Comparison","Ac measured Ub","+0.75",u$assignment_mean[u$group=="Ac"]),
    claim("layout",12,"Qualification","outer minimum kb","3",discord_zones$outer[1]/1000),
    claim("layout",12,"Qualification","outer maximum kb","12.5",discord_zones$outer[2]/1000),
    claim("review",12,"Comparison","KR windows","761",k),
    claim("review",12,"Comparison","Ac windows","2,733",a),
    aa("Source","bp","500",core$width_bp),aa("Key result","KR","−7.52",core$KR),
    aa("Key result","Ac","+7.29",core$Ac),aa("Qualification","KR windows","761",k),
    aa("Qualification","Ac windows","2,733",a),
    aa("note 2","developmental screen","20",unique(support$normal_gain)),
    aa("note 2","KR windows","761",k),aa("note 2","Ac windows","2,733",a),
    aa("note 3","center width","500",core$width_bp),
    aa("note 3","KR outer","+1.24",outer$KR),aa("note 3","Ac outer","+2.88",outer$Ac),
    aa("note 3","pool comparisons","four pool contrasts",ncol(read.delim("84_spatial_recount/figures/position.tsv")[c("F1","F2","M1","M2")]),4),
    aa("note 4","5mCG","14.01",at("core","adult_M")$separation),
    aa("note 4","total","14.81",core$separation),
    bb("Comparison","covered","13,221",registered),bb("Key result","Ac loss","+3.45",central$A_vs_neither),
    bb("note 2","minimum large response","0.5",unique(scores$large)),
    bb("note 2","maximum small response, exclusive","0.15",unique(scores$small)),
    bb("note 3","A only","+3.45",central$A_vs_neither),
    bb("note 3","U only","−0.33",central$U_vs_neither),
    bb("note 3","A only flanks","+2.62",mid$A_vs_neither),
    bb("note 3","U only flanks","+1.17",mid$U_vs_neither))
stopifnot(at("core","adult_H")$Ac<0,at("core","adult_H")$KR<0)
save_claims(rows,"04")
