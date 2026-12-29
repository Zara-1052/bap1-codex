# 88_maturation/section_88m01_comparison_sites.R
# Can a difference in developmental stage explain the spatial DNA contrast?
# Unit: a selected genomic interval, assignment of held-out pools and matching weight.
# Inputs: 81d panel and support flags, 79a pool map and 45a library identities.
# Outputs: 88_maturation/tables/{panel,weights,exclusions}.rds, figure_ids.tsv and assignments.tsv.
# Working directory: research/R
# Rscript 88_maturation/section_88m01_comparison_sites.R

suppressPackageStartupMessages(library(dplyr))
source("81_joint_sites/selected_panel.R")
source("88_maturation/maturation_sites.R")
for (folder in c(mature_tables,mature_sites)) dir.create(folder,recursive=TRUE,showWarnings=FALSE)
regions <- read_panel_map()
support <- panel_masks()
initial <- assigned_weights()
libraries <- read.delim("45_acquisition/tables/libraries.tsv")
assignments <- transfer_map()

# 1. Keep the earlier common window population. Require clean
# 25 kb neighborhoods, including both extended exclusion regions.
stopifnot(identical(regions$row,support$row),!anyDuplicated(regions$row))
panel <- regions[support$windows,]
omit <- initial[!initial$row %in% panel$row,]
bad <- with(panel,!clean | (chrom=="chr8" & center+12500>30000000 & center-12500<72000000) |
            (chrom=="chr6" & center+12500>64725000 & center-12500<64735000) |
            (center-start!=250 & panel!="ring") | end-start!=width)
if (any(bad)) {print(head(panel[bad,]));stop("Interval outside population")}
print(count(panel,panel))
print(count(omit,comparison,group))
saveRDS(panel,file.path(mature_tables,"panel.rds"))
saveRDS(omit,file.path(mature_tables,"exclusions.rds"))

# 2. Retain each original arm and assignment separately. Each
# combination has unit total mass after support filtering.
weights <- initial %>% filter(row %in% panel$row) %>% group_by(assignment,comparison,group) %>%
       mutate(w=weight/sum(weight)) %>% ungroup() %>% as.data.frame()
sums <- weights %>% group_by(assignment,comparison,group) %>%
        summarize(n=n(),retained=sum(weight),normalized=sum(w),.groups="drop")
stopifnot(setequal(weights$row,panel$row),min(weights$weight)>0,
  !anyDuplicated(weights[c("row","assignment","comparison")]),nrow(sums)==48,
  max(abs(sums$normalized-1))<1e-12)
print(head(sums))
saveRDS(weights,file.path(mature_tables,"weights.rds"))
write_precise(sums,file.path(mature_tables,"starting_mass.tsv"))

# 3. A screen at P12 uses the numbered replicate. The adult screen
# uses batch. The evaluation pools must agree on sex and come from
# the opposite replicate or batch at each age.
stopifnot(all(libraries$offset==0:15),!anyDuplicated(assignments$column),nrow(assignments)==8,
       all(with(assignments,column==paste0("w",early_screen,adult_screen,sex))))
ids <- data.frame(assignment=assignments$column)
for (age in c("P12","adult")) for (g in c("control","mutant")) {
  id <- assignments[[paste(age,g,sep="_")]]
  pool <- libraries[match(id,libraries$sample_id),]
  test <- if (age=="P12") as.integer(sub(".*-","",id))!=assignments$early_screen else
                           pool$batch!=assignments$adult_screen
  stopifnot(all(pool$stage==age),all(pool$condition==g),all(test),
            all(toupper(substr(pool$sex,1,1))==assignments$sex))
  ids[[paste0(age,if (g=="control") "_C" else "_M")]] <- paste0("T",pool$offset)
}
print(ids)
write_precise(assignments,file.path(mature_tables,"assignments.tsv"))
write_precise(ids,file.path(mature_tables,"figure_ids.tsv"))
cat(nrow(panel),"unique genomic intervals and",nrow(weights),"weights in",mature_tables,"\n")
