# Rscript verification/rna/check_65_partitions.R from research/R in mariner_env
source("verification/rna/histone_checks.R")
source("shared/formats.R")
folder <- file.path(runs65,"partitions")
replay <- "verification/rna/iterations/65_partitions"
checks <- list()
# Original counts over all eight public BAMs. The original program
# stopped before saving the entire measurement. Recover both rules.
ids <- read65("samples.tsv",folder)$id
keys <- c("chrom","s0","end")
get_block <- function(paths) {
  do.call(rbind,lapply(paths,function(path) data.table::fread(path,header=FALSE,nThread=1L,data.table=FALSE)))
}
counts <- read65("first_end.tsv.gz",folder)
for (id in ids) {
  files <- file.path("verification/rna/iterations/65_windows",paste0(id,"_",1:4,".tsv"))
  y <- get_block(files)
  names(y) <- c(keys,id)
  checks[[id]] <- compare_sheet(counts[names(y)],y,paste("all read-one positions",id),key=keys,atol=0,rtol=0)
}
x <- read65("all_mates.tsv.gz",folder)
y <- get_block(file.path("verification/rna/iterations/65_multicov",sprintf("%02d.tsv",1:16)))
names(y) <- c(keys,ids)
checks$both <- compare_sheet(x,y,"all-mate multicov",key=keys,atol=0,rtol=0)
trials <- read65("recovered_splits.tsv",folder)
for (rule in c("first_end","all_mates")) {
  x <- trials[trials$source==rule & trials$rank<=5,]
  y <- read65(paste0(rule,"_grouped.tsv"),replay)
  expected <- with(x,data.frame(run,rank,windows,pearson_r=round(abs_r,4),fold_group1=grouped_as_mut,fold_group2=grouped_as_ctrl))
  checks[[rule]] <- compare_sheet(expected,y,paste(rule,"abandoned grouping test"),atol=0,rtol=0)
}
# Check every signed assignment, not just the top three.
signed <- read65("midpoint_splits.tsv",folder)
overlap <- subset(read65("v_may_partition.tsv",folder),shift==0)
choices <- subset(read65("largest_overlap.tsv.gz",folder),shift==0 & selected)
for (marker in c("H2AK119ub","H3K27me3")) {
  file <- if (marker=="H2AK119ub") "label_partition_h2aub.tsv" else "label_partition_h3k27me3.tsv"
  d <- read65(file,folder)
  y <- read65(file,original65)
  checks[[file]] <- compare_sheet(round65(d[names(y)],c("abs_r","r_of_genotype_split"),4L),y,
                         file,atol=0,rtol=0)
  for (label in unique(d$run)) {
    r <- subset(signed,mark==marker & run==label)
    q <- read65(paste0(marker,"_",label,"_signed.tsv"),replay)
    x <- with(r,data.frame(groupA=ifelse(signed_r>0,grouped_as_mut,grouped_as_ctrl),
                 groupB=ifelse(signed_r>0,grouped_as_ctrl,grouped_as_mut),r=signed_r))
    name <- paste(marker,label)
    checks[[name]] <- compare_sheet(x,q,name,key=c("groupA","groupB"),signed="r",atol=1e-10,rtol=1e-10)
  }
  y <- read65(paste0(marker,"_chosen.tsv"),replay)
  x <- with(choices[choices$mark==marker,],data.frame(wid,cid_c=parent,olen=overlap))
  checks[[paste(marker,"selection")]] <- compare_sheet(x,y,paste(marker,"wid to cid"),key="wid",atol=0,rtol=0)
  x <- overlap[overlap$mark==marker,]
  y <- read65(paste0(marker,"_overlap.tsv"),replay)
  checks[[paste(marker,"other")]] <- compare_sheet(x[names(y)],y,paste(marker,"independent groupings"),atol=1e-10,rtol=1e-10)
}
# The archived display came from the higher-coordinate parent of
# the only tie. Reproduce it and both outcomes of independent
# interpreter runs. Keep the entire earlier-order check separately.
late <- rbind(overlap[overlap$mark=="H2AK119ub",],read65("tied_splits.tsv",folder))
y <- read65("v_may_partition.tsv",review65)
fields <- grep("^r_|^abs_",names(late),value=TRUE)
checks$review <- compare_sheet(round65(late[names(y)],fields,4L),y,"archived tie resolution",atol=0,rtol=0)
seed_dir <- file.path(replay,"seed_order")
repeats <- read65("assignments.tsv",seed_dir)
ambiguous <- read65("equal_overlap.tsv",folder)
stopifnot(setequal(repeats$parent,ambiguous$parent))
for (i in seq_len(nrow(repeats))) {
  trial <- read65(paste0("groups_",repeats$seed[i],".tsv"),seed_dir)
  x <- if (repeats$parent[i]==max(ambiguous$parent)) late else overlap
  checks[[paste0("seed",i)]] <- compare_sheet(round65(x[names(y)],fields,4L),trial,
               paste("hash order",repeats$seed[i]),atol=0,rtol=0)
}
x <- read65("chrX_calls.tsv",folder)
log <- readLines(file.path(dpa65,"verify/logs/v_sex_chrx.log"))
line <- with(x,sprintf("chrX up %d down %d | autosomes+other up %d down %d",x_up,x_down,other_up,other_down))
checks$x <- compare_sheet(data.frame(line),data.frame(line=sub(".*txt: ","",grep("chrX up",log,value=TRUE))),"X chromosome calls")
x <- read65("group_assignments.tsv",folder)
stopifnot(all((x$column %in% c("ctrl3","mut3"))==(x$sex_call=="M")),
          all((x$column %in% c("ctrl3","mut2"))==x$switched),
          sum(x$switched)==4L)
august <- readRDS(file.path(folder,"ub_summit_august.rds"))
reference <- readRDS(file.path(early65,"direct/summit/fit.rds"))
checks$august <- compare_sheet(august$posterior,reference$posterior,
               "restored eight-library summit labels",atol=1e-9,rtol=1e-9)
# Compare PCA coordinates by axis after alignment, retaining how
# frequently R and NumPy happened to choose opposite orientations.
p <- read65("pca_scores.tsv",folder)
members <- read65("pca_population.tsv.gz",folder)
alignment <- list()
for (marker in unique(p$mark)) for (population in c("all","called")) {
  original <- read_npz(file.path(replay,paste0(marker,"_",population,".npz")))
  x <- p[p$mark==marker & p$set==population & p$method=="audit",]
  m <- members[members$mark==marker,]
  use <- if (population=="all") m$measured else m$selected
  stopifnot(identical(use,as.logical(original$mask)),identical(x$sample,ids))
  a <- as.matrix(x[c("PC1","PC2")])
  b <- original$scores
  orientation <- sign(colSums(a*b))
  adjusted <- sweep(a,2L,orientation,"*")
  colnames(b) <- colnames(adjusted)
  name <- paste(marker,population)
  alignment[[name]] <- data.frame(marker,population,component=1:2,orientation)
  checks[[name]] <- compare_sheet(as.data.frame(adjusted),as.data.frame(b),name,atol=1e-9,rtol=1e-9)
  checks[[paste(name,"variance")]] <- compare_sheet(data.frame(share=c(x$PC1_pct[1],x$PC2_pct[1])),
         data.frame(share=original$var),paste(name,"variance"),atol=1e-9,rtol=1e-9)
}
write_precise(do.call(rbind,alignment),"verification/rna/65_pca_orientation.tsv")
x <- read65("pca_p12_marks.tsv",folder)
y <- read65("pca_p12_marks.tsv",original65)
for (i in seq_len(nrow(x))) {
  a <- alignment[[i]]
  for (j in 1:2) {
    rows <- p[p$mark==a$marker[1] & p$set==a$population[1] & p$method=="audit",]
    col <- paste0("PC",j)
    x[[paste0(col,"_scores")]][i] <- paste(sprintf("%s:%.1f",rows$sample,rows[[col]]*a$orientation[j]),collapse=";")
  }
}
x <- round65(x,grep("_pct",names(x),value=TRUE),1L)
x <- round65(x,grep("_sep",names(x),value=TRUE),2L)
checks$coordinates <- compare_sheet(x,y,"published P12 PC scores",atol=0,rtol=0)
x <- subset(read65("pca_steps.tsv",folder),method=="audit")
y <- read65("v_pca.tsv",review65)
x$subset <- ifelse(x$stage=="called","FDR<0.05","all")
x <- round65(round65(x,"var_pct",1),c("sep_collection","sep_genotype"),2)
checks$pca <- compare_sheet(x[names(y)],y,"review PC scores",atol=0,rtol=0)
svg <- read65("svg_fingerprints.tsv")
old <- read65("svg_fingerprints.tsv",original65)
checks$svg <- compare_sheet(svg[names(old)],old,"rendered plot marks",key=c("file","plot"),atol=0,rtol=0)
write_checks(do.call(rbind,checks),"verification/rna/65_partitions.tsv")
