# 29_coding/section_29c14_gene_responses.R
# Do whole-gene H3K27me1 and H3K27me3 changes use the same measured territory?
# Unit    A GENCODE coding gene in the complete eligible population.
# Inputs  29c07 gene identities, 29c12 library totals and 29c13 fitted changes.
# Outputs 29_coding/tables/coding_methyl_forms.tsv.gz and the full gene-by-library log profiles.
# From research/R in mariner_env run
# Rscript 29_coding/section_29c14_gene_responses.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_coding/tables"
genes <- fread(file.path(out,"coding_genes.tsv.gz"),na.strings="NA")
primary <- "coding_map30_depth_main"
marks <- c("me1","adult","early")
halves <- list(A=1:2,B=3:4)
read_measurement <- function(mark,field,compressed=TRUE) {
  path <- paste0("coding_",mark,"_",field,if (compressed) ".tsv.gz" else ".tsv")
  fread(file.path(out,path),na.strings="NA")
}

# 29c14.1  Keep every eligible gene, including low-count records ----
# The logFC comes from the quasi-likelihood model. An omitted
# low-count row has no fitted effect or q value for that mark.
joint <- genes[eligible==TRUE]
setcolorder(joint,c("id",setdiff(names(joint),"id")))
for (mark in marks) {
  d <- read_measurement(mark,"models")[model==primary]
  stopifnot(!anyDuplicated(d$id),all(d$id %in% joint$id))
  k <- match(joint$id,d$id)
  joint[,(mark):=d$logFC[k]]
  joint[,(paste0("q_",mark)):=d$q[k]]
  cat(mark,nrow(d),"fits,",sum(is.na(k)),"omitted after count filtering\n")
}
print(joint[!is.na(me1) & is.na(adult)][1:3,.(id,name,retained_bp,me1,q_me1,adult)])

# 29c14.2  Keep individual and split-sample effects separate ----
# For a descriptive split use log2 CPM after adding half a count
# per gene. The groups A and B contain two control and two mutant
# samples apiece. Subtract each control from its numbered mutant,
# then take the mean across the selected replicate numbers.
signals <- list()
for (mark in marks) {
  s <- read_measurement(mark,"libraries",FALSE)
  d <- read_measurement(mark,"counts")[scope=="coding" & mode=="map30"]
  y <- d[match(joint$id,id)]
  stopifnot(identical(joint$id,y$id),all(joint$retained_bp==y$bp),
            all(s$rep==rep(1:4,2L)),all(s$condition==rep(c("ctrl","mut"),each=4L)))
  count <- as.matrix(y[,s$key,with=FALSE])
  log_cpm <- log2(sweep((count+.5)*1e6,2L,s$map30,"/"))
  control <- log_cpm[,1:4]
  change <- log_cpm[,5:8]-control
  joint[,(paste0(mark,"_mean_count")):=rowMeans(count)]
  joint[,(paste0(mark,"_mean_delta")):=rowMeans(change)]
  for (half in names(halves)) {
    idx <- halves[[half]]
    joint[,(paste0(mark,"_ctrl_",half)):=rowMeans(control[,idx])]
    joint[,(paste0(mark,"_delta_",half)):=rowMeans(change[,idx])]
  }
  signals[[mark]] <- log_cpm
}
print(joint[name %in% c("Rims1","Mctp1","Lsamp","Zbtb20"),
        .(name,retained_bp,me1,adult,early,me1_delta_A,me1_delta_B)])
saveRDS(list(id=joint$id,profiles=signals),file.path(out,"coding_split_signals.rds"))
write_precise(joint,file.path(out,"coding_methyl_forms.tsv.gz"))
cat("Saved",nrow(joint),"gene records and split-sample measurements in",out,"\n")
