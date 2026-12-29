# 84_spatial_recount/section_84a_omit_chromosomes.R
# Does the spatial result survive direct subtraction in the correct pool pairs?
# Unit: a band, fitted arm, held-out pair and optional autosome deletion.
# Inputs: 45a libraries, 55 calibration, 59j weights, 79a assignments,
#         81d profiles and 82d fitted weights.
# Outputs: 84_spatial_recount/tables/{allocations.tsv,individual.rds}
# Working directory: research/R
# Rscript 84_spatial_recount/section_84a_omit_chromosomes.R

suppressPackageStartupMessages(library(dplyr))
source("84_spatial_recount/recount_design.R")
dir.create(audit_tables,recursive=TRUE,showWarnings=FALSE)
pools <- read.delim("45_acquisition/tables/libraries.tsv")
manifest <- read.delim("../manifests/evoc_samples.tsv")
calibration <- read.delim("55_regulatory/tables/calibration_gain_quadratic.tsv")
raw <- readRDS("59_masking/tables/rematch_ub_6_windows.rds")
assignments <- transfer_map()
map <- read_panel_map()
peaks <- four_groups()
windows <- raw_windows()
bands <- c("core","mid","outer","region","full")

# 1. Reconstruct the sample names from position alone. At P12 the suffix
# numbers distinguish libraries within batch 3. Adult suffixes denote batch.
i <- 0:15
young <- i<8L
female <- i%%4L<2L
control <- i%%8L<4L
expected <- paste0("evoC-Bap1-",ifelse(young,"P12-",""),ifelse(control,"ctrl-","mut-"),
                   ifelse(female,"F","M"),ifelse(young,paste0("-",1L+i%%2L),ifelse(i%%2L,"-B2","")))
stopifnot(identical(manifest$sample_id,pools$sample_id),all(pools$offset==i),
          all(pools$sample_id==expected),all(pools$condition==ifelse(control,"control","mutant")),
          all(pools$sex==ifelse(female,"female","male")),all(pools$stage==ifelse(young,"P12","adult")),
          all(pools$batch==ifelse(young,3L,1L+i%%2L)))
offset <- setNames(pools$offset,pools$sample_id)
assignments$early <- unname(offset[assignments$P12_control])
assignments$adult <- unname(offset[assignments$adult_control])
stopifnot(all(assignments$early+4L==offset[assignments$P12_mutant]),
          all(assignments$adult+4L==offset[assignments$adult_mutant]))
print(assignments)

# 2. Confirm the separation of screening, calibration and outcome.
# The earlier screen could use different library numbers at each age.
for (j in seq_len(nrow(assignments))) {
  a <- assignments[j, ]
  id <- paste0("gain_quadratic_",a$early_screen,a$adult_screen,"_",a$sex)
  entry <- calibration[calibration$name==id, ]
  used <- c(a$early,a$adult,entry$calibration_early,entry$calibration_adult)
  selection <- as.integer(strsplit(entry$selection,",")[[1]])
  if (nrow(entry)!=1L || entry$held_early!=a$early || entry$held_adult!=a$adult ||
      anyDuplicated(used) || any(used %in% selection)) stop("Overlap or wrong held pair in ",id)
}

# 3. Trace each surviving raw-U weight back through the site number
# and both coordinates. Linked sites can recur under other assignments.
old <- raw %>% filter(scenario=="read_only") %>%
  transmute(assignment=paste0("w",early,adult,test_sex),group=arm,ref=site,chrom,start,old_weight=weight)
linked <- windows %>% left_join(select(map,row,ref,chrom,start),by="row",relationship="many-to-one") %>%
  left_join(old,by=c("assignment","group","ref","chrom","start"),relationship="one-to-one")
lost <- filter(linked,is.na(old_weight) | weight!=old_weight)
if (nrow(lost)) { print(head(lost)); stop("Raw-U weight transfer changed") }
print(head(linked))
print(windows %>% group_by(group,assignment) %>% summarise(n=n(),mass=sum(weight),.groups="drop"))

# 4. Select one pair per sex for each four-group fit. At fold 0 we set
# aside the second batch and suffix. At fold 1 we set aside the first.
arm <- function(d,panel,rot,early,adult,weight) {
  k <- match(d$row,map$row)
  stopifnot(!anyNA(k),!anyDuplicated(k),length(unique(d$group))==1L)
  list(panel=panel,group=d$group[1],rot=as.character(rot),early=early,adult=adult,
       index=k,chr=map$chr_n[k],weight=weight)
}
choices <- list()
by_fit <- split(peaks,list(peaks$group,peaks$fold,peaks$rot),drop=TRUE)
for (d in by_fit) {
  fold <- d$fold[1]
  stopifnot(abs(sum(d$w)-1)<1e-12)
  for (sex in c("female","male")) {
    ctrl <- pools[pools$sex==sex & pools$condition=="control", ]
    ap <- ctrl$offset[ctrl$stage=="adult" & ctrl$batch!=fold+1L]
    ep <- ctrl$offset[ctrl$stage=="P12" & endsWith(ctrl$sample_id,as.character(2L-fold))]
    stopifnot(length(ep)==1L,length(ap)==1L)
    choices[[length(choices)+1L]] <- arm(d,"main",d$rot[1],ep,ap,d$w)
  }
}
for (d in split(windows,list(windows$group,windows$assignment),drop=TRUE)) {
  a <- assignments[assignments$column==d$assignment[1], ]
  stopifnot(nrow(a)==1L)
  choices[[length(choices)+1L]] <- arm(d,"raw_U",a$column,a$early,a$adult,d$weight)
}
allocations <- bind_rows(lapply(choices,function(x)
  data.frame(x[1:5],n=length(x$index),mass=sum(x$weight))))
print(count(allocations,panel,group,early,adult))
write_precise(allocations,file.path(audit_tables,"allocations.tsv"))

# 5. Inspect the same CpGs under all 19 chromosome deletions. Average
# within each pool first. The share denominator omits untyped modified
# calls, which remain in T. All changes are mutant minus control in points.
core <- panel_dna("core")
one <- which(allocations$panel=="main" & allocations$group=="A" & allocations$rot=="0")[1]
example <- choices[[one]]
print(head(core[example$index,c("row","nCG",paste0("T",c(example$adult,example$adult+4L)))]))
print(head(recount_pair(core,example,"core")))
parts <- lapply(bands,function(band) {
  dna <- panel_dna(band)
  stopifnot(identical(dna$row,map$row))
  bind_rows(lapply(choices,function(x) recount_pair(dna,x,band)))
})
individual <- bind_rows(parts)
keys <- c("zone","panel","group","rot","stage","pair","drop")
stopifnot(!anyDuplicated(individual[keys]))
saveRDS(individual,file.path(audit_tables,"individual.rds"))
cat(nrow(linked),"old weights traced and",nrow(individual),"pool comparisons saved in",audit_tables,"\n")
