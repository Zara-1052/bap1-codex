# 84_spatial_recount/section_84l_position_table.R
# Which comparisons produced the two spatial panels in the synthesis?
# Unit: a 500 bp window or active peak, with one adult contrast per band.
# Inputs: 59j read matches, 81d DNA and 81i mark changes, 82d weights,
#         82g spatial effects and 84d–e eligibility.
# Outputs: 84_spatial_recount/figures/{position,position_support,ub_changes}.tsv
# Working directory: research/R
# Rscript 84_spatial_recount/section_84l_position_table.R

suppressPackageStartupMessages(library(dplyr))
source("84_spatial_recount/recount_design.R")
figures <- file.path(audit_root,"figures")
dir.create(figures,showWarnings=FALSE)
windows <- raw_windows()
fits <- four_groups()
panel <- read_panel_map()
masks <- panel_masks()
cohort <- read.delim(file.path(audit_tables,"scale_screens.tsv"))
raw <- readRDS("59_masking/tables/rematch_ub_6_windows.rds")
bands <- c("core","mid","outer")
choices <- c("KR","Ac","U_vs_neither","A_vs_neither")
effects <- read.delim(file.path(match_tables,"effects.tsv.gz"))
data.table::setDTthreads(1L)

# 1. Panel A reports changes inside each of two matched groups of
# developmental windows. Panel B reports additional changes at peaks,
# relative to peaks with small changes in both marks.
older <- windows %>% group_by(group) %>% summarise(distinct=n_distinct(row),.groups="drop")
active <- fits %>% group_by(group) %>% summarise(distinct=n_distinct(row),.groups="drop")
stopifnot(all(masks$main[match(fits$row,masks$row)]),length(unique(cohort$total))==1L)
support <- bind_rows(mutate(older,panel="A"),mutate(active,panel="B"),
          data.frame(group=c("all_covered","after_depth"),distinct=c(sum(masks$main),cohort$total[1]),panel="B"))
print(support)
write_precise(support,file.path(figures,"position_support.tsv"))

# 2. Recalculate the H2AK119ub label in A from the selection statistic
# at the surviving sites, letting each assignment contribute one eighth.
# The date-average of log ratios in 81i is a distinct description.
raw_changes <- raw %>% filter(scenario=="read_only") %>%
   transmute(ref=site,assignment=paste0("w",early,adult,test_sex),group=arm,lab_logFC)
linked <- windows %>% left_join(select(panel,row,ref),by="row",relationship="many-to-one") %>%
  left_join(raw_changes,by=c("ref","assignment","group"),relationship="one-to-one")
stopifnot(!anyNA(linked$lab_logFC))
selection <- linked %>% group_by(group,assignment) %>%
   summarise(ub=weighted.mean(lab_logFC,weight),n=n(),.groups="drop")
marks <- read.delim(file.path(joint_tables,"average_marks.tsv.gz")) %>%
   filter(mask=="windows",spec=="raw_U",assay=="adult_ub",zone=="core",dates=="all")
ub <- selection %>% group_by(group) %>% summarise(assignment_mean=mean(ub),.groups="drop") %>%
   left_join(select(marks,group,by_date=effect),by="group",relationship="one-to-one")
print(ub)
write_precise(ub,file.path(figures,"ub_changes.tsv"))

# 3. Keep all four pool differences in the plot table. The age is
# adult throughout. Only genomic intervals appear as bars. The earlier
# figure consumed eight significant digits, kept here for replotting.
A <- effects %>% filter(mask=="windows",spec=="raw_U",model=="frozen",comparison %in% choices[1:2]) %>%
  mutate(panel="A")
B <- effects %>% filter(mask=="main",spec=="group",model=="control",comparison %in% choices[3:4]) %>%
  mutate(panel="B")
data <- bind_rows(A,B) %>% filter(outcome=="adult_T",zone %in% bands) %>%
  rename(lo=genome_lo,hi=genome_hi) %>% arrange(match(comparison,choices),match(zone,bands))
stopifnot(!anyDuplicated(data[c("comparison","zone")]),nrow(data)==length(choices)*length(bands),
          max(abs(rowMeans(data[measured_pairs])-data$effect))<1e-10)
print(select(data,panel,comparison,zone,effect,lo,hi))
print(filter(A,outcome=="adult_T",zone=="region",comparison=="KR"))
write_precise(data,file.path(figures,"position_complete.tsv"))
display <- data %>% mutate(across(where(is.numeric),~as.numeric(sprintf("%.8g",.x))))
write_precise(display,file.path(figures,"position.tsv"))
cat(nrow(data),"contrasts with their measured pool differences saved in",figures,"\n")
