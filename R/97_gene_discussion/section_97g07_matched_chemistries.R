# 97_gene_discussion/section_97g07_matched_chemistries.R
# Can EM-seq recover the local total change at the same CpGs in the same mice?
# Slide 27 and HTML 17. Unit is a shared CpG, then one high-low pair per gene.
# Inputs are 01f donor links, 38a pools, 38j3 strand counts and 97g01 tails.
# Outputs in 97_gene_discussion/tables are shared_mice.tsv, EM_selection.tsv.gz,
# EM_positions.tsv.gz, EM_genes.tsv.gz and matched_chemistries.tsv.
# Working directory is research/R
# Rscript 97_gene_discussion/section_97g07_matched_chemistries.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("38_gene_contacts/scale_models.R")
setDTthreads(1L)
tables <- "97_gene_discussion/tables"
input <- "38_gene_contacts/tables"
positions <- fread(file.path(tables,"positions.tsv.gz"))
sites <- readRDS(file.path(input,"chemistry_sites.rds"))
pools <- fread(file.path(input,"libraries.tsv"))[stage=="adult"]
donors <- fread("01_measurements/tables/deep_EM_evoC.tsv")
minimum_per_strand <- 1L
keys <- c("gene","chrom","start")

# 1. Compare two assays on the same donors. Keep each of the three
# donor tags per pool. Do not count a repeated assay as another cohort.
roster <- donors[,.(mice=.N,tags=paste(sort(tag),collapse=",")),
                 by=.(sample,em_sample,sex,batch,condition)]
roster[,offset:=pools$offset[match(sample,pools$sample_id)]]
setorder(roster,offset)
stopifnot(!anyDuplicated(donors$tag),!anyDuplicated(roster$em_sample),
          identical(roster$offset,8:15),all(roster$mice==3L),
          all(roster$condition==rep(c("ctrl","mut"),each=4)),
          all(roster$batch==pools$batch),all(roster$sex==toupper(substr(pools$sex,1,1))))
print(roster)
write_precise(roster,file.path(tables,"shared_mice.tsv"))

# 2. Start at all deep EM sites in 38j3. Retain only the random panel
# and require both strands to have observations in all eight libraries.
# The acetylation label is fixed by the 5 kb interval containing the C.
deep <- sites[EM==TRUE]
top <- positions[ranking=="ac20"]
assignment <- top[deep,on=keys,which=TRUE]
if(anyNA(assignment)) {
  print(deep[which(is.na(assignment))[1],.(chrom,start,pos,gene)])
  stop("Missing 5 kb assignment")
}
stopifnot(all(deep$pos>=deep$start & deep$pos<deep$start+5000))
labels <- deep[,.(chrom,start,pos,gene,background)]
labels[,side:=top$side[assignment]]
labels[,top_gene:=top$fifth[assignment]==5L]
counts <- unlist(lapply(roster$em_sample,paste0,c("_p_n","_m_n")))
labels[,minimum:=do.call(pmin,as.list(deep[,..counts]))]
labels[,usable:=top_gene & side!="middle" & background & minimum>=minimum_per_strand]
labels[,both_sides:=all(c("high","low") %in% side[usable]),by=gene]
labels[,include:=usable & both_sides]
print(labels[usable==TRUE,.(sites=.N,genes=uniqueN(gene)),by=.(side,both_sides)])
write_precise(labels,file.path(tables,"EM_selection.tsv.gz"))

# 3. For a single pool average the two strand percentages. The evoC
# percentages at exactly these sites come from the common grid with
# combined read counts. Both comparisons use mutant minus control.
rows <- which(labels$include)
x <- deep[rows]
observed <- function(id) {
  plus <- x[[paste0(id,"_p_mod")]]/x[[paste0(id,"_p_n")]]
  minus <- x[[paste0(id,"_m_mod")]]/x[[paste0(id,"_m_n")]]
  100*(plus+minus)/2
}
em <- vapply(roster$em_sample,observed,numeric(nrow(x)))
evoc <- as.matrix(x[,paste0("T",roster$offset),with=FALSE])
print(labels[rows[1]])
print(data.table(sample=roster$sample,EM=em[1, ],evoC=evoc[1, ]))
frames <- labels[rows,.(chrom,start,pos,gene,side)]
for (j in 1:4) {
  suffix <- paste0(roster$sex[j],roster$batch[j])
  set(frames,j=paste0("EM_",suffix),value=em[,j+4]-em[,j])
  set(frames,j=paste0("evoC_",suffix),value=evoc[,j+4]-evoc[,j])
}
frames[,EM:=rowMeans(em[,5:8]-em[,1:4])]
frames[,evoC:=rowMeans(evoc[,5:8]-evoc[,1:4])]
write_precise(frames,file.path(tables,"EM_positions.tsv.gz"))

# 4. Average sites within each tail of each gene, then compare the
# two gene means. The interval in the meeting table omits chromosomes.
# Each of the four matched contrasts remains available below.
outcomes <- setdiff(names(frames),c("chrom","start","pos","gene","side"))
means <- frames[,lapply(.SD,mean),by=.(gene,chrom,side),.SDcols=outcomes]
long <- melt(means,id.vars=c("gene","chrom","side"),variable.name="measure",variable.factor=FALSE)
paired <- dcast(long,gene+chrom+measure~side,value.var="value")
paired[,gap:=high-low]
stopifnot(!anyNA(paired))
write_precise(paired,file.path(tables,"EM_genes.tsv.gz"))
summary <- paired[,{
  estimates <- vapply(0:19,function(k) mean(gap[chrom!=paste0("chr",k)]),0)
  bounds <- genomic_interval(estimates)
  list(genes=.N,high_sites=sum(frames$side=="high"),low_sites=sum(frames$side=="low"),
       high=mean(high),low=mean(low),gap=bounds[1],lo=bounds[2],hi=bounds[3])
},by=measure]
print(summary)
write_precise(summary,file.path(tables,"matched_chemistries.tsv"))
cat(nrow(frames),"shared CpGs and",uniqueN(frames$gene),"genes saved in",tables,"\n")
