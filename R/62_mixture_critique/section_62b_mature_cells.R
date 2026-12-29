# 62_mixture_critique/section_62b_mature_cells.R
# Which CpGs are jointly measured across mature cerebellar reference classes?
# Unit    A counted cytosine on one strand in one reference nucleus, then a dyad in a pooled class.
# Inputs  60a cell key, 62a dyad order and compact direction/atlas accession arrays.
# Outputs 62_mixture_critique/tables/nuclei.tsv, atlas.rds and by_nucleus.rds.
# From research/R in mariner_env run   Rscript 62_mixture_critique/section_62b_mature_cells.R

source("62_mixture_critique/dna_inputs.R")
cells <- read.delim("60_composition/tables/reference_manifest.tsv")
dyads <- readRDS(file.path(out,"dyads.rds"))
n <- length(dyads$index)

# 1. Use the same identities and split assignments as the reference study.
# Keep granule cells first and preserve input order within both groups.
cells <- cells[order(cells$category!="Granule",method="radix"),]
stopifnot(!anyDuplicated(cells$cell),!anyDuplicated(cells$acc),all(cells$category %in% twelve),
          all(tapply(cells$half,cells$Sample,function(x) length(unique(x)))==1))
key <- data.frame(cell=cells$cell,category=cells$category,acc=cells$acc,sample=cells$Sample,
                  half=cells$half,region=cells$CEMBARegion,cluster=cells$CellGroup)
print(with(key,table(category,half)))
example <- nucleus_counts(key$acc[1])
print(head(data.frame(site=dyads$index[example$index]-1L,position=dyads$pos[example$index],
                      strand=example$strand,modified=example$counts[,1],depth=example$counts[,2])))

# 2. Collapse strands by adding integer calls at the same dyad first.
# Retain the per-cell counts for the separate common-site comparison in 62g.
modified <- depth <- matrix(0L,n,length(twelve),dimnames=list(NULL,twelve))
counts <- list()
entries <- list()
for (k in seq_len(nrow(key))) {
  id <- key$acc[k]
  path <- direction_file(file.path("atlas",id))
  d <- nucleus_counts(id)
  stopifnot(min(d$index)>=1L,max(d$index)<=n)
  collapsed <- rowsum(d$counts,d$index,reorder=FALSE)
  i <- as.integer(rownames(collapsed))
  stopifnot(all(diff(i)>0),nrow(collapsed)==length(d$index)-sum(diff(d$index)==0L))
  label <- key$category[k]
  modified[i,label] <- modified[i,label]+as.integer(collapsed[,1])
  depth[i,label] <- depth[i,label]+as.integer(collapsed[,2])
  counts[[id]] <- cbind(index=i,modified=as.integer(collapsed[,1]),depth=as.integer(collapsed[,2]))
  entries[[k]] <- data.frame(key[k,],positions=length(d$index),pairs=sum(diff(d$index)==0L),
    coverage=sum(d$counts[,2]),bytes=file.size(path),sha256=sha(path),source=path)
  if (k%%25L==0L) cat(k,"of",nrow(key),id,nrow(collapsed),"distinct dyads\n")
}
nuclei <- do.call(rbind,entries)
stopifnot(all(colSums(depth)==tapply(nuclei$coverage,nuclei$category,sum)[twelve]))
print(data.frame(cell=twelve,measured=colSums(depth>0),coverage=colSums(depth)))
write_precise(nuclei,file.path(out,"nuclei.tsv"))
saveRDS(list(modified=modified,depth=depth),file.path(out,"atlas.rds"))
saveRDS(counts,file.path(out,"by_nucleus.rds"))
cat(sum(nuclei$positions),"cytosines in",nrow(nuclei),"nuclei. Saved to",out,"\n")
