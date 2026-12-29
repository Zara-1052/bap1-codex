# 65_methylation_panels/section_65p11_heatmap_selection.R
# Which GST losses appear together in the laboratory heatmap?
# Unit    One sampled peak among all significant adult MeCP2-GST peaks.
# Inputs  66s1 reconstructed control and change tracks, 66q3 CG labels,
#         65p05 chromatin-state labels on all tested peaks.
# Outputs 65_methylation_panels/tables/ heatmap_{sample,scaling,clusters,
#         shares,profiles,state_composition,direction}.tsv and heatmap.rds.
# From research/R run
# Rscript 65_methylation_panels/section_65p11_heatmap_selection.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_panels/panel_inputs.R")
tracks <- as.data.frame(readRDS(file.path(assay_tables,"legacy62/peaks.rds"))$peaks)
cg <- as.data.frame(readRDS(file.path(assay_tables,"legacy56/measured.rds")))
states <- read_panel_file("gst_states.rds")
key <- c("Chr","Start","End")
marks <- c("mecp2","k27me3","k119ub","k27me1","k27ac","atac","k4me3","k36me3","cg_mc","cg_hmc")
labels <- c("MeCP2","H3K27me3","H2AK119ub","H3K27me1","H3K27ac","ATAC-seq","H3K4me3",
            "H3K36me3","CG 5mC","CG 5hmC")
sample_size <- 5000L
seed <- 42L
k <- 4L

# 1. A sorted three-column merge with the CG annotation determined the
# input order for sampling. Changing this order changes the selected sites.
stopifnot(!anyDuplicated(cg[key]),!anyDuplicated(tracks[key]),
          all(tracks$Chr==states$chr & tracks$Start==states$start & tracks$End==states$end),
          identical(tracks$mecp2_class,states$mecp2_class))
peaks <- data.frame(tracks[key],input_row=states$input_row,mecp2_class=states$mecp2_class,
  chromatin_state=states$chromatin_state,bed_state=states$bed_state)
merged <- merge(peaks,cg[c(key,"cg_class")],by=key,all.x=TRUE,sort=TRUE)
merged$cg_class[is.na(merged$cg_class)] <- "Unknown"
selected <- filter(merged,mecp2_class!="Not Significant")
stopifnot(nrow(merged)==nrow(peaks))
print(table(selected$mecp2_class,selected$chromatin_state))

# 2. The signal file used by the lab is missing. Its reconstruction in
# 66s1 retains every input peak, including noncanonical contigs.
# Restore the original 15-digit text handoff, then log and standardize
# each control signal over significant peaks before sampling.
wire_value <- function(x) {
  ok <- is.finite(x)
  x[ok] <- as.numeric(sprintf("%.15g",x[ok]))
  x
}
control <- as.matrix(tracks[selected$input_row,paste0(marks,"_ctrl")])
change <- as.matrix(tracks[selected$input_row,paste0(marks,"_log2fc")])
logged <- z <- wire_value(control)
scaling <- list()
for (j in seq_along(marks)) {
  v <- logged[,j]
  positive <- v[is.finite(v) & v>0]
  offset <- if(length(positive)) max(quantile(positive,.05),1e-6) else 1e-6
  y <- log2(v+offset)
  mu <- mean(y,na.rm=TRUE)
  sigma <- sd(y,na.rm=TRUE)
  stopifnot(is.finite(sigma),sigma>0)
  z[,j] <- (y-mu)/sigma
  scaling[[j]] <- data.frame(mark=labels[j],n_positive=length(positive),missing=sum(is.na(y)),
        offset,mean=mu,sd=sigma)
}
z[is.na(z)] <- 0
change <- wire_value(change)
change[is.na(change)] <- 0
scales <- bind_rows(scaling)
print(scales)
write_precise(scales,file.path(panel_dir,"heatmap_scaling.tsv"))

# 3. Use the same sample for both displays. Clip the displayed values
# before computing Euclidean distances. Each display gets its own tree.
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(seed)
draw <- sample(nrow(selected),sample_size)
display <- function(values) {
  m <- values[draw,,drop=FALSE]
  m[m>3] <- 3
  m[m< -3] <- -3
  dimnames(m) <- list(paste0("p",seq_along(draw)),labels)
  tree <- hclust(dist(m,method="euclidean"),method="ward.D2")
  list(matrix=m,tree=tree,group=paste("Cluster",cutree(tree,k=k)))
}
level <- display(z)
fold <- display(change)
sampled <- selected[draw,]
sampled$sample_index <- draw
sampled$cluster <- level$group
sampled$change_cluster <- fold$group
sampled$pc <- sampled$chromatin_state %in% polycomb
sampled$pc_bed <- sampled$bed_state %in% polycomb
print(head(sampled))
print(table(sampled$cluster,sampled$mecp2_class))
write_precise(sampled,file.path(panel_dir,"heatmap_sample.tsv"))
saveRDS(list(control=level,change=fold,peaks=sampled),file.path(panel_dir,"heatmap.rds"))

# 4. A cluster contains gains as well as losses. Count the Polycomb-like
# peaks within each of these groups before asking about enrichment
# against the below-threshold peaks, which are absent from the heatmap.
shares <- sampled %>% group_by(mecp2_class) %>% summarise(n_polycomb_like=sum(pc),
           n=n(),fraction=mean(pc),n_bed=sum(pc_bed),.groups="drop")
clusters <- sampled %>% group_by(cluster,mecp2_class) %>%
    summarise(sum=sum(pc),count=n(),sum_bed=sum(pc_bed),.groups="drop")
profiles <- data.frame(cluster=sampled$cluster,level$matrix,check.names=FALSE) %>%
  tidyr::pivot_longer(-cluster,names_to="mark",values_to="z") %>%
  group_by(cluster,mark) %>% summarise(mean_z=mean(z),se=sd(z)/sqrt(n()),.groups="drop")
composition <- function(x) {
  data.frame(cluster=sampled$cluster,label=x) %>% count(cluster,label) %>%
    group_by(cluster) %>% mutate(frac=n/sum(n)) %>% ungroup()
}
print(shares)
print(clusters)
write_precise(shares,file.path(panel_dir,"heatmap_shares.tsv"))
write_precise(clusters,file.path(panel_dir,"heatmap_clusters.tsv"))
write_precise(profiles,file.path(panel_dir,"heatmap_profiles.tsv"))
write_precise(composition(sampled$chromatin_state),file.path(panel_dir,"heatmap_state_composition.tsv"))
write_precise(composition(sampled$mecp2_class),file.path(panel_dir,"heatmap_direction.tsv"))
cat("Saved two trees and their plot tables in",panel_dir,"\n")
