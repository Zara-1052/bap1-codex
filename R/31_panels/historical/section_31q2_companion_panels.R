# 31_panels/historical/section_31q2_companion_panels.R
# Which loop selections and PC1 estimates accompanied each printed overlap comparison?
# Unit    an adult loop, observed loop end, paired anchor class, PC1 bin or library
# Inputs  30d–e refits, 30i loop classifications and 31l PC1 estimates
# Outputs 31_panels/historical/staging/ 2A, 2C, 2F tables and shared S1 estimates
# Working directory research/R
# Rscript 31_panels/historical/section_31q2_companion_panels.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
tables <- "31_panels/tables"
out <- "31_panels/historical/staging"
loops <- "30_loops/tables"
membership <- fread(file.path(loops,"membership.tsv.gz"))
fates <- fread(file.path(loops,"panelF.tsv"))
states <- c("Active_Promoter","Bivalent_Promoter","Repressed_Promoter","Polycomb",
            "Active_Enhancer","Poised_Enhancer","CTCF_Site","Other")
orders <- c(invariant="non_significant",down="down_in_mutant",up="up_in_mutant")
versions <- c(dec19="historical",later_lab="lab")

# 31q2.1  Restore the old and new volcano selections ----
# An identifier can acquire a different coordinate on selecting the
# finest representative. The volcano itself only kept coordinates,
# log2 fold, adjusted probability, direction and a significance flag.
for (version in names(versions)) {
  choice <- versions[[version]]
  path <- file.path(out,version)
  dir.create(path,recursive=TRUE,showWarnings=FALSE)
  groups <- membership[rule==choice]
  volcano <- groups[,.(chr1,start1,end1,chr2,start2,end2,logFC,FDR,direction,significant=FDR<.05)]
  stopifnot(all(volcano$significant==(volcano$direction!="non_significant")))
  print(volcano[,.N,by=direction])
  write_precise(volcano,file.path(path,"F2A_loop_volcano.tsv.gz"))

  # 31q2.2  Count arm occurrences for 2C and loops for 2F ----
  # A shared coordinate is counted once per occurrence in 2C.
  # The two-CTCF definition in 2F can overlap another loop class.
  composition <- data.table(class=states)
  for (name in names(orders)) {
    selected <- groups[direction==orders[[name]]]
    ends <- c(selected$anchor1_type,selected$anchor2_type)
    matched <- match(ends,states,nomatch=length(states))
    composition[,(name):=tabulate(matched,length(states))/length(ends)*100]
  }
  stopifnot(max(abs(colSums(composition[,!"class"])-100))<1e-10)
  write_precise(composition,file.path(path,"F2C_anchor_type_composition.tsv"))
  fate <- fates[rule==choice,.(loop_class=class,n=loops,pct_lost=100*lost/loops,
     pct_invariant=100*below_cutoff/loops,pct_gained=100*gained/loops,OR_lost,fisher_p)]
  print(fate[,.(loop_class,n,pct_lost,pct_gained)])
  write_precise(fate,file.path(path,"F2F_loop_fate_by_class.tsv"))
}

# 31q2.3  Preserve the PC1 and PCA tables in supplementary-panel order ----
# The plotting script projects the six centered library observations
# onto two full-SVD axes. The 31l implementation recovers that transform
# even though the earlier staging command left it inside a comment.
supplement <- file.path(out,"S1")
dir.create(supplement,showWarnings=FALSE)
pca <- fread(file.path(tables,"s1_pca.tsv"))
variance <- fread(file.path(tables,"s1_variance.tsv"))
for (stage in c("adult","P13")) {
  values <- fread(file.path(tables,paste0("s1_diff_",stage,".tsv.gz")),na.strings="NA")
  published <- values[,.(chrom,start,pc1_ctrl,pc1_mut,dPC1,padj,sig,flip)]
  scores <- pca[age==stage,.(sample,PC1,PC2)]
  stopifnot(!anyDuplicated(published,by=c("chrom","start")),nrow(scores)==6L)
  print(published[,.(rows=.N,up=sum(sig & dPC1>0),down=sum(sig & dPC1<0))])
  write_precise(published,file.path(supplement,paste0("S1_pc1_diff_",stage,".tsv.gz")))
  write_precise(scores,file.path(supplement,paste0("S1_pca_",stage,".tsv")))
}
printed <- variance[,.(tp,PC1_var=round(PC1_var,1L),PC2_var=round(PC2_var,1L))]
write_precise(printed,file.path(supplement,"S1_pca_variance.tsv"))
cat("Saved old and revised loop panels and common S1 inputs in",out,"\n")
