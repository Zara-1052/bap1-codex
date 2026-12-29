# 38_gene_contacts/section_38w1_gene_profiles.R
# Do other genes resemble Kirrel3, and where does their 5hmCG gap differ?
# Unit  one measured 5 kb interval per chromosome, start and coding gene
# Inputs  03 gene coordinates, 38c DNA, 38d1 RNA and chromatin changes,
#         38f1–2 activity references, 38g2 tail weights and 38h1 gene fifths
# Outputs  tables/viewer/{positions.rds,gene_index.tsv.gz,summary.tsv.gz,
#          omitted_genes.tsv.gz,bin_precision.tsv}
# Working directory  research/R
# Rscript 38_gene_contacts/section_38w1_gene_profiles.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
folder <- "38_gene_contacts/tables"
out <- file.path(folder,"viewer")
dir.create(out,showWarnings=FALSE)
coding <- fread("03_regions/tables/genes.tsv.gz")
candidate <- fread(file.path(folder,"scale_candidates.tsv.gz"))
grid <- readRDS(file.path(folder,"grid.rds"))
states <- readRDS(file.path(folder,"states.rds"))
positions <- readRDS(file.path(folder,"scale_input.rds"))
secondary <- readRDS(file.path(folder,"secondary.rds"))
weights <- readRDS(file.path(folder,"scale_weights.rds"))[reference=="ac20"]
fifths <- readRDS(file.path(folder,"scale_genes.rds"))[local=="ac20" & mass=="equal"]
pools <- fread(file.path(folder,"libraries.tsv"))[order(offset)]
keys <- c("chrom","start","gene")
chromatin <- c("d_adult_ub","d_adult_ac","d_adult_atac","d_adult_me3")
biological <- unlist(lapply(c("M","H","T"),paste0,0:15))
display <- c("offset","n","tier","P20","P21",chromatin,biological)
example <- "Kirrel3"

# 38w1.1  Align the independent tables on all three fields ------------------
# A gene can be excluded for having too few measured positions, lacking
# external expression support or both. A missing adult lab RNA estimate
# is different. It need not exclude an otherwise well-supported gene.
excluded <- candidate[selected==FALSE]
print(excluded[, .(genes=.N),by=.(enough,reference)])
write_precise(excluded,file.path(out,"omitted_genes.tsv.gz"))
stopifnot(identical(pools$offset,0:15),!anyDuplicated(coding$gene_id),!anyDuplicated(fifths$gene),
          !anyDuplicated(positions,by=keys),setequal(candidate[selected==TRUE,gene],positions$gene))
align <- function(source) {
    stopifnot(!anyDuplicated(source,by=keys))
    j <- source[positions,on=keys,which=TRUE]
    if (anyNA(j)) {print(positions[which(is.na(j))[1], ..keys]);stop("Missing genomic record")}
    stopifnot(!anyDuplicated(j))
    source[j]
}
dna <- align(grid)
lab <- align(states)
normal <- align(secondary)
selected <- align(weights)
bins <- positions[, .(chrom,start,gene,ac20,adult_gc)]
bins[, offset := start %/% 5000L]
bins[, n := dna$n]
bins[, tier := sign(selected$within)]
bins[, P20 := 2^ac20 - .05]
bins[, P21 := log2((normal$P21_IP+.01)/(normal$P21_input+.01))]
bins <- cbind(bins,lab[,c("name","gene_id","ar_lfc","rna_exact",chromatin),with=FALSE],
              dna[, ..biological])
stopifnot(all(bins$start==bins$offset*5000),all(bins$n>=10))
setorder(bins,name,start)
print(bins[name==example,.(gene_id,chrom,start,n,tier,P20,P21)][1:4])

# 38w1.2  Keep a zero-based offset for the first position of each gene ------
# The index stores the full annotated span. The measured bins occupy
# only parts of that span. No value is imputed at a gap in the profile.
genes <- bins[, .(symbol=name[1],gene_id=gene_id[1],chrom=chrom[1],bins=.N,
       row=.I[1]-1L, n_per_tail=.N %/% 5L, n_high=sum(tier==1), n_low=sum(tier== -1),
       CPM_granule=2^adult_gc[1]-.5, gene_RNA_adult_log2fc=ar_lfc[1],
       rna_version_equal=rna_exact[1], first=min(start),last=max(start)+5000L,
       separated=min(ac20[tier>0])>max(ac20[tier<0]),
       unique_record=uniqueN(name)==1L & uniqueN(gene_id)==1L & uniqueN(chrom)==1L &
           uniqueN(ar_lfc)==1L & uniqueN(rna_exact)==1L & all(diff(start)>0L)), by=gene]
annotation <- coding[match(genes$gene_id,gene_id)]
stopifnot(!anyNA(annotation$gene_id),all(annotation$chrom==genes$chrom),
          all(annotation$name==genes$symbol),all(annotation$gene_type=="protein_coding"),
          all(annotation$start<=genes$first),all(annotation$end>=genes$last))
genes[, start:=annotation$start]
genes[, end:=annotation$end]
genes[, strand:=annotation$strand]
genes[, fifth:=fifths$ac20_q[match(gene,fifths$gene)]]
stopifnot(nrow(genes)==nrow(fifths),!anyDuplicated(genes$symbol),all(genes$unique_record),
          all(genes$separated),all(genes$n_per_tail==genes$n_high & genes$n_per_tail==genes$n_low),
          all(genes$row==c(0,head(cumsum(genes$bins),-1))),all(genes$fifth %in% 1:5))
index <- genes[,.(symbol,gene_id,chrom,start,end,strand,gene,bins,row,fifth,n_per_tail,
                 CPM_granule,gene_RNA_adult_log2fc,rna_version_equal)]
cat(nrow(index),"genes,",sum(index$bins),"positions,",sum(is.na(index$gene_RNA_adult_log2fc)),
    "genes without a matched RNA contrast\n")
print(index[symbol==example])

# 38w1.3  Check what the single-precision browser table will retain ---------
# The original display stores a row as 57 little-endian floats. Retain
# full precision in the R table and expose any rounding on conversion.
# M, H and T already came from single-precision site-to-bin summaries.
values <- as.matrix(bins[, ..display])
stopifnot(all(is.finite(values)),ncol(values)==57L)
bytes <- writeBin(as.vector(t(values)),raw(),size=4L,endian="little")
displayed <- matrix(readBin(bytes,"numeric",size=4L,n=length(values),endian="little"),
                    nrow(values),byrow=TRUE,dimnames=dimnames(values))
difference <- abs(displayed-values)
precision <- data.table(field=display,rounded=colSums(difference>0),max_abs=apply(difference,2,max))
stopifnot(all(difference[,biological]==0),all(difference[,1:9]<=1e-7+1e-6*abs(values[,1:9])))
print(precision[rounded>0])
write_precise(precision,file.path(out,"bin_precision.tsv"))
saveRDS(list(values=values,libraries=pools,rows=bins[,.(chrom,start,gene,gene_id,name)]),
        file.path(out,"positions.rds"))

# 38w1.4  Use a separate 5hmCG share for each position and DNA pool -------
# F is derived from H and M, not T, because T includes untyped calls.
# Give every eligible interval the same weight within each gene and arm.
# The index records the signed average of the four mutant-control contrasts.
M <- displayed[,paste0("M",0:15)]
H <- displayed[,paste0("H",0:15)]
T <- displayed[,paste0("T",0:15)]
stopifnot(min(M+H)>0)
F <- 100*H/(M+H)
signals <- list(M=M,H=H,T=T,F=F)
ids <- match(bins$gene,index$gene)
groups <- list(all=rep(TRUE,nrow(bins)), high=bins$tier>0, low=bins$tier<0)
starts <- c(adult=8L,P12=0L)
summary <- list()
for (mark in names(signals)) for (age in names(starts)) {
    measured <- signals[[mark]][,starts[[age]]+1:8]
    means <- list()
    for (region in names(groups)) {
        use <- groups[[region]]
        counts <- tabulate(ids[use],nbins=nrow(index))
        stopifnot(all(counts>0))
        means[[region]] <- rowsum(measured[use,],ids[use])/counts
    }
    means$gap <- means$high - means$low
    for (region in names(means)) {
        mu <- means[[region]]
        delta <- rowMeans(mu[,5:8]-mu[,1:4])
        name <- paste(age,mark,region,sep="_")
        set(index,j=name,value=delta)
        summary[[name]] <- data.table(symbol=index$symbol,age,mark,region,
            control=rowMeans(mu[,1:4]),mutant=rowMeans(mu[,5:8]),change=delta)
    }
    # Local and gene-scale calculations use the same positions. Here the
    # signed difference was formed after the high and low means per pool.
    key <- if (age=="adult") mark else paste0(mark,"_P12")
    previous <- fifths[[key]][match(index$gene,fifths$gene)]
    stopifnot(max(abs(index[[paste(age,mark,"gap",sep="_")]]-previous))<1e-8)
}
summaries <- rbindlist(summary)
print(summaries[symbol==example & age=="adult" & mark=="H"])
write_precise(index,file.path(out,"gene_index.tsv.gz"))
write_precise(summaries,file.path(out,"summary.tsv.gz"))
cat("Saved",nrow(index)*8L,"contrasts and all interval summaries in",out,"\n")
