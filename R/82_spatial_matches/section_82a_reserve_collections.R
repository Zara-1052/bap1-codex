# 82_spatial_matches/section_82a_reserve_collections.R
# Can a chromatin response be selected, matched and measured on separate dates?
# Unit: a legal assignment of the four adult ubiquitin and three acetylation dates.
# Inputs: 80m selection dates and 81e library identities.
# Outputs: 82_spatial_matches/tables/{rotations,roles}.tsv
# Working directory: research/R
# Rscript 82_spatial_matches/section_82a_reserve_collections.R

suppressPackageStartupMessages(library(dplyr))
source("82_spatial_matches/response_design.R")
dir.create(match_tables,recursive=TRUE,showWarnings=FALSE)
meta <- band_libraries()
splits <- read.delim(file.path(discord_tables,"splits.tsv"))
days <- function(k) sort(unique(meta$collection[meta$stage=="adult" & meta$mark==k]))
ub <- days("ub")
ac <- days("ac")
both <- intersect(ub,ac)
stopifnot(length(ub)==4L,length(ac)==3L,length(both)==1L)
print(ub)
print(ac)

# 1. Use two of four H2AK119ub dates and one of three H3K27ac dates
# for selection. Calibration and evaluation each get one unused date
# per assay. A day shared by the two marks must play the same role.
u <- date_orders(ub)
a <- date_orders(ac)
u <- u[u[,1]<u[,2], ]
records <- list()
for (i in seq_len(nrow(u))) for (j in seq_len(nrow(a))) {
  if ((u[i,3]==both)!=(a[j,2]==both) || (u[i,4]==both)!=(a[j,3]==both)) next
  pick <- paste(u[i,1:2],collapse="|")
  split <- splits$split[splits$ub_sel==pick & splits$ac_sel==a[j,1]]
  stopifnot(length(split)==1L)
  records[[length(records)+1L]] <- data.frame(split,cal_ub=u[i,3],cal_ac=a[j,2],
                                               test_ub=u[i,4],test_ac=a[j,3])
}
rotations <- bind_rows(records)
stopifnot(!anyDuplicated(rotations))
print(table(rotations$split))
print(head(rotations))

# 2. Follow one assignment to the actual libraries. Reusing dates
# across assignments does not increase the number of mice.
roles <- bind_rows(lapply(seq_len(nrow(rotations)),function(i) {
  d <- rotations[i, ]
  libraries <- filter(meta,stage=="adult",mark %in% c("ub","ac"))
  libraries %>% mutate(rot=i-1L,split=d$split,
      role=case_when(collection==if_else(mark=="ub",d$cal_ub,d$cal_ac)~"calibration",
                     collection==if_else(mark=="ub",d$test_ub,d$test_ac)~"test",TRUE~"selection")) %>%
    select(rot,split,mark,role,collection,gt,name)
}))
print(filter(roles,rot==0L))
write_precise(rotations,file.path(match_tables,"rotations.tsv"))
write_precise(roles,file.path(match_tables,"roles.tsv"))
cat(nrow(rotations),"rotations and",n_distinct(rotations$split),"selections in",match_tables,"\n")
