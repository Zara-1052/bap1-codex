# 57_alternatives/section_57x01_control_screens.R
# What would a technical or biological alternative have to explain?
# Unit: a chosen strand of a normally gaining CpG in one paired comparison.
# Inputs: 57a EM-seq panel, 53d scores and 56a control screens.
# Outputs: 57_alternatives/tables/assignments.tsv, selected.rds, targets.tsv.
# Working directory: research/R
# Rscript 57_alternatives/section_57x01_control_screens.R

suppressPackageStartupMessages(library(dplyr))
source("57_alternatives/pool_assignments.R")
dir.create(review_folder,recursive=TRUE,showWarnings=FALSE)
em <- em_panel()
panel <- em$panel
x <- strand_design(panel)
cutoff <- 2
depth <- 3L
print(assignments)
stopifnot(max(em$depth)<10000,all(round(em$depth[em$depth>0]*em$percent[em$depth>0]/100)==
              em$methylated[em$depth>0]))

# 1. M1 and F1 refer to separate donors in the same batch. The first
# comparison measures M1, uses F1 to choose directions in some controls,
# and reserves batch 2 controls for the regional definition.
one <- assignments[1,]
print(em$samples[c(one$j,one$j+4L,one$opp,one$opp+4L)])
masks <- screen_sites(panel,one$screen)
i <- which(masks$gain & abs(x[,"A"])>=cutoff & em$min_depth>=depth)
measured <- oriented_calls(em$percent,i,sign(x[i,"A"]),one$j,one$j+4L)
print(head(data.frame(panel[i,1:3],measured)))
print(colMeans(measured))

# 2. Calculate each signed change at the dyad before averaging.
# Keep the windows and selected rows to recover an exclusion by position.
selected <- targets <- list()
for (id in rownames(assignments)) {
  a <- assignments[id,]
  eligible <- screen_sites(panel,a$screen)$gain
  strong <- eligible & abs(x[,"A"])>=cutoff
  rows <- which(strong & em$min_depth>=depth)
  oriented <- oriented_calls(em$percent,rows,sign(x[rows,"A"]),a$j,a$j+4L)
  gap <- (oriented[,3]-oriented[,4])-(oriented[,1]-oriented[,2])
  selected[[id]] <- rows
  targets[[id]] <- data.frame(a,gain=sum(eligible),strong=sum(strong),sites=length(rows),
       windows=length(unique(count_windows(panel)[rows])),gap_change=mean(gap),row.names=NULL)
}
results <- bind_rows(targets)
print(results)
write_precise(assignments,file.path(review_folder,"assignments.tsv"))
write_precise(results,file.path(review_folder,"targets.tsv"))
saveRDS(selected,file.path(review_folder,"selected.rds"))
cat("Stored",length(selected),"selections in",review_folder,"\n")
