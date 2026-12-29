# 97_chromatin_discussion/section_97c14_peak_deciles.R
# How does H2AK119ub change from the least to the most acetylated adult peaks?
# Unit    One eligible adult control H3K27ac interval in each ranking split.
# Inputs  22g peak counts, metadata and measured genotype changes.
# Outputs 97_chromatin_discussion/tables/{activity_members.tsv.gz,activity_splits.tsv,panel_d.tsv}.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c14_peak_deciles.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)

folder <- "22_ubiquitin/tables/temporal"
libraries <- read.delim(file.path(folder,"libraries.tsv"))
counts <- read.delim(file.path(folder,"peak_counts.tsv.gz"),check.names=FALSE)
changes <- read.delim(file.path(folder,"element_effects.tsv.gz")) %>% filter(base_ok)
rank_dates <- sort(unique(libraries$date[libraries$mark=="ac" & libraries$age=="adult"]))
stopifnot(!anyDuplicated(counts$id),!anyDuplicated(changes$id))
i <- match(changes$id,counts$id)
if(anyNA(i)) { print(changes[which(is.na(i))[1],]);stop("Missing peak") }

# 1. Rank on normal acetylation from just one day, leaving the
# other two H3K27ac collections to estimate the genotype response.
# 22g added half a fragment before dividing by readable depth.
ac <- filter(libraries,mark=="ac",age=="adult")
cpm <- sweep(as.matrix(counts[i,ac$name])+.5,2,ac$readable_total,"/")*1e6
rownames(cpm) <- changes$id
assign_activity <- function(date_id) {
  ranking <- ac$name[ac$date==date_id & ac$genotype=="ctrl"]
  level <- log2(rowMeans(cpm[,ranking,drop=FALSE]))
  breaks <- quantile(level,seq(0,1,.1),type=7)
  stopifnot(!anyDuplicated(breaks))
  # A tie at an interior cut stays in the lower decile.
  decile <- cut(level,breaks,right=TRUE,include.lowest=TRUE,labels=FALSE)
  test <- setdiff(rank_dates,date_id)
  contrast <- lapply(test,function(d) {
    control <- ac$name[ac$date==d & ac$genotype=="ctrl"]
    mutant <- ac$name[ac$date==d & ac$genotype=="mut"]
    log2(rowMeans(cpm[,mutant,drop=FALSE]))-log2(rowMeans(cpm[,control,drop=FALSE]))
  })
  data.frame(id=changes$id,date=date_id,level,decile,
      ub=changes$adult_ub,ac=rowMeans(do.call(cbind,contrast)),row.names=NULL)
}
first <- assign_activity(rank_dates[1])
print(head(first))
print(table(first$decile))

# 2. Panel D uses every adult H2AK119ub collection. The
# level-strata analysis also averaged two complementary splits
# of ubiquitin dates. Equal averaging gives the same result.
members <- bind_rows(lapply(rank_dates,assign_activity))
by_split <- members %>% group_by(date,decile) %>%
  summarise(peaks=n(),ub=mean(ub),ac=mean(ac),.groups="drop")
points <- by_split %>% group_by(decile) %>%
  summarise(dates=n(),ub=mean(ub),ac=mean(ac),.groups="drop") %>%
  mutate(ub_step=ub-lag(ub))
print(points)
cat("Eligible peaks",nrow(changes),"of",nrow(counts),"\n")
cat("Highest minus lowest decile",points$ub[10]-points$ub[1],"log2\n")
write_precise(members,file.path(out,"activity_members.tsv.gz"))
write_precise(by_split,file.path(out,"activity_splits.tsv"))
write_precise(points,file.path(out,"panel_d.tsv"))
cat("Saved adult activity ranks and all panel D coordinates in",out,"\n")

