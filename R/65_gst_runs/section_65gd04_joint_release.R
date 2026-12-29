# 65_gst_runs/section_65gd04_joint_release.R
# Does the difference between releases persist in genes measured by both?
# Unit    A jointly measured symbol with one DNA interval and an assigned GST test.
# Inputs  65gd03 profiles, 65gd01 list of assigned August symbols, 70h neuronal mappings.
# Outputs 65_gst_runs/tables/gene_releases/{joint.rds,exclusive.tsv,pairwise.tsv,
#         joint_membership.tsv.gz,shared_only.tsv,assigned_universes.tsv}.
# From research/R run
# Rscript 65_gst_runs/section_65gd04_joint_release.R

source("65_gst_runs/gene_releases.R")
master <- release_table("master.rds")
august <- readLines(file.path(run_tables,"aug_gst_symbols.txt"))
neuronal <- unique(read.delim("70_purkinje/tables/neuronal_mappings.tsv.gz")$symbol)
stopifnot(!anyDuplicated(august))

# 1. Use each peak's own FDR and sign. The coordinated DNA category
# is defined independently on the archival mC and hmC q values.
label_gene <- function(d) {
  named <- d[d$CG_tested & d$GST_tested,]
  named$is_neuronal <- named$gene %in% neuronal
  named$GST_nearest_gain <- named$GST_nearest_direction=="gain"
  named$GST_any_gain <- named$GST_any_direction %in% c("gain_only","both")
  stopifnot(!anyNA(named$cg_coordination),!anyDuplicated(named$gene))
  named
}
joint <- lapply(master,label_gene)
feb <- joint$H1
aug <- joint$H5
joint$H4 <- feb[feb$gene %in% august,]
print(with(feb,table(GST_nearest_gain,cg_coordination)))
print(with(aug,table(GST_nearest_gain,cg_coordination)))
selected <- release_odds(feb$GST_nearest_gain,feb$cg_coordination,"GST nearest gain x CG coordinated")
print(selected)

# 2. Recover the exclusive three-way table and four historical Fisher
# comparisons. The nearest test and any gain can differ when a gene
# has several peaks, or has both up and down peaks.
association <- function(d) {
  with(d,rbind(
     release_odds(GST_nearest_gain,cg_coordination,"GST nearest gain x CG coordinated"),
     release_odds(GST_any_gain,cg_coordination,"Any GST gain x CG coordinated"),
     release_odds(is_neuronal,cg_coordination,"Neuronal x CG coordinated"),
     release_odds(is_neuronal,GST_nearest_gain,"Neuronal x GST nearest gain")))
}
exclusive <- pairwise <- list()
for (id in names(joint)) {
  x <- joint[[id]]
  classes <- as.data.frame(with(x,table(is_neuronal,cg_coordination,GST_nearest_gain)))
  stopifnot(sum(classes$Freq)==nrow(x))
  exclusive[[id]] <- data.frame(label=id,classes)
  pairwise[[id]] <- data.frame(label=id,association(x))
}
results <- do.call(rbind,pairwise)
print(results[results$comparison=="GST nearest gain x CG coordinated",])
write_precise(do.call(rbind,exclusive),file.path(releases_dir,"exclusive.tsv"))
write_precise(results,file.path(releases_dir,"pairwise.tsv"))
saveRDS(joint,file.path(releases_dir,"joint.rds"))

# 3. The August total is not the number of February genes retained.
# Count the gain status on both sides of the intersection, and repeat
# the August measurement after restricting to the same genes as H4.
membership <- data.frame(gene=master$H1$gene)
membership$feb <- membership$gene %in% feb$gene
membership$aug <- membership$gene %in% aug$gene
membership$common <- membership$feb & membership$aug
membership$kept_in_H4 <- membership$gene %in% joint$H4$gene
stopifnot(all(membership$common==membership$kept_in_H4))
for (id in names(joint)) {
  x <- joint[[id]]
  i <- match(membership$gene,x$gene)
  membership[[paste0(id,"_nearest")]] <- x$GST_nearest_gain[i]
  membership[[paste0(id,"_any")]] <- x$GST_any_gain[i]
}
common <- subset(membership,common)
aug_common <- aug[aug$gene %in% common$gene,]
stopifnot(setequal(aug_common$gene,joint$H4$gene))
counts <- data.frame(feb=nrow(feb),aug=nrow(aug),shared=nrow(common),
      feb_only=sum(membership$feb & !membership$aug),aug_only=sum(!membership$feb & membership$aug))
print(counts)
shared <- rbind(data.frame(label="February",association(joint$H4)),
                data.frame(label="August",association(aug_common)))
print(shared)
write_precise(membership,file.path(releases_dir,"joint_membership.tsv.gz"))
write_precise(counts,file.path(releases_dir,"assigned_universes.tsv"))
write_precise(shared,file.path(releases_dir,"shared_only.tsv"))
cat("Saved all six joint populations and the matched August comparison in",releases_dir,"\n")
