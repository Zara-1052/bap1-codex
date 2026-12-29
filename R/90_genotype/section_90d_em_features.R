# 90_genotype/section_90d_em_features.R
# Do the same adult pools retain the Bap1 interval in a second DNA assay?
# Unit  summed non-CG coverage in a whole exon or intron per EM-seq pool
# Inputs  eight laboratory EM-seq CH feature tables and mm10 boundaries
# Outputs  90_genotype/tables/em_* including candidate-gene decisions
# Working directory  research/R. Rscript 90_genotype/section_90d_em_features.R

source("90_genotype/control_loci.R")
source("shared/formats.R")
root <- "/data2/codex/repos/emseq-repo/results/02b_features"
out <- "90_genotype/tables"
pools <- paste0(rep(c("ctrl_","mut_"),each=4),c("M1","M2","F1","F2"))
boundary <- 31254032L
seed <- 20261219L
dir.create(out,showWarnings=FALSE,recursive=TRUE)

# 90d.1  Keep one copy of each interval within a gene and pool ------------
# These are existing sums of CH coverage. Neither a UTR entry nor a second
# copy of an exon should add its calls again. Pool-specific missing rows
# must stay distinct from features present with zero coverage.
key <- c("gene_name","chr","start","end")
read_pool <- function(pool) {
    path <- file.path(root,paste0(pool,"_feature_mch.tsv"))
    x <- fread(path,select=c(key,"sample_id","feature_type","total_coverage"))
    stopifnot(all(x$sample_id==pool),all(x$end>x$start))
    use <- x[feature_type %in% c("Exon","Intron")]
    copies <- duplicated(use,by=key)
    cat(pool,nrow(x)-nrow(use),"other annotations,",sum(copies),"repeated coordinates\n")
    list(counts=use[!copies,c(key,"sample_id","total_coverage"),with=FALSE],duplicates=use[copies])
}
features <- lapply(pools,read_pool)
repeated <- rbindlist(lapply(features,"[[","duplicates"))
long <- rbindlist(lapply(features,"[[","counts"))
wide <- dcast(long,gene_name+chr+start+end~sample_id,value.var="total_coverage")
incomplete <- wide[!complete.cases(wide)]
shared <- wide[complete.cases(wide)]
setorder(shared,gene_name,chr,start,end)
print(shared[gene_name=="Bap1",.(start,end,ctrl_F2,mut_F2)])
write_precise(repeated,file.path(out,"em_duplicates.tsv.gz"))
write_precise(incomplete,file.path(out,"em_missing.tsv.gz"))

# 90d.2  Retain entire features in the three windows -----------------------
# Coordinates in mm10 are 0-based, half open. Relative to exon 6 start,
# the flanks are confined to Bap1. Features crossing a boundary are lost.
left <- c(31251449L,31253575L)-boundary
middle <- c(31254032L,31256791L)-boundary
right <- c(31257289L,31259944L)-boundary
feature_part <- function(a,b,x) {
    fcase(a>=x+left[1] & b<=x+left[2],"left",
          a>=x+middle[1] & b<=x+middle[2],"core",
          a>=x+right[1] & b<=x+right[2],"right",default="outside")
}
target <- shared[gene_name=="Bap1"]
target[,part:=feature_part(start,end,boundary)]
print(target[,.(rows=.N,first=min(start),last=max(end)),by=part])
write_precise(target,file.path(out,"em_bap1_features.tsv"))

# 90d.3  Draw one placement within each eligible gene in name order -------
# Skip overlapping annotations. A gap is allowed, and only whole features
# enter at every candidate. The upper endpoint is inclusive after the
# strict hi > lo eligibility check.
genes <- shared[,.(chr=chr[1],n_chr=uniqueN(chr),overlap=any(start[-1]<end[-.N]),
                   lo=min(start)-left[1],hi=max(end)-right[2]),by=gene_name]
genes[,candidate:=gene_name!="Bap1" & chr %in% autosomes & n_chr==1 & !overlap & hi>lo]
rng <- reticulate::import("numpy")$random$default_rng(seed)
genes[candidate==TRUE,x:=as.integer(rng$integers(as.integer(lo),as.integer(hi+1L)))]
genes[gene_name=="Bap1",x:=boundary]
genes[,masked:=FALSE]
for (i in seq_len(nrow(avoid))) {
    genes[candidate==TRUE & chr==avoid$chrom[i] & x+left[1]<avoid$end[i] & x+right[2]>avoid$start[i],masked:=TRUE]
}
test <- merge(shared,genes[!is.na(x) & !masked,.(gene_name,x)],by="gene_name")
test[,part:=feature_part(start,end,x)]
support <- test[,.(nc=sum(part=="core"),nl=sum(part=="left"),nr=sum(part=="right")),by=gene_name]
genes <- merge(genes,support,by="gene_name",all.x=TRUE)
genes[,use:=!is.na(nc) & nc>=3L & nl>=2L & nr>=2L]
print(genes[, .N,by=.(candidate,masked,use)])
write_precise(genes,file.path(out,"em_placements.tsv.gz"))

# 90d.4  Return whole-feature counts for every retained gene ----------------
assigned <- test[gene_name %in% genes[use==TRUE,gene_name] & part!="outside"]
assigned[,locus:=ifelse(gene_name=="Bap1","Bap1",paste0(gene_name,"@",x))]
observations <- melt(assigned,id.vars=c("locus","part"),measure.vars=pools,
                     variable.name="library",value.name="depth",variable.factor=FALSE)
counts <- observations[,.(core=sum(depth[part=="core"]),flank=sum(depth[part!="core"]),
                           core_rows=sum(part=="core"),flank_rows=sum(part!="core")),
                       by=.(locus,library)]
counts[,`:=`(condition=ifelse(startsWith(library,"ctrl"),"control","mutant"),stage="adult")]
stopifnot(nrow(counts)==length(pools)*sum(genes$use),counts[locus=="Bap1",.N]==length(pools))
print(counts[locus=="Bap1"])
write_precise(assigned,file.path(out,"em_assigned.tsv.gz"))
write_precise(counts,file.path(out,"em_deep_counts.tsv.gz"))
cat("Saved assigned features and",sum(genes$use)-1,"null loci in",out,"\n")
