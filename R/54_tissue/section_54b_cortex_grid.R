# 54_tissue/section_54b_cortex_grid.R
# Which P21 whole-cortex ratios are observed at shared mm10 dyads?
# Unit: one published ratio per library and covered zero-based mm9 CpG.
# Inputs: 46d two-base maps, 54a file identities and Gu GEO bedGraphs.
# Outputs: 54_tissue/cortex/chr*.rds, tables/gu_cortex_{by_chr,joint}.tsv.
# Working directory: research/R
# Rscript 54_tissue/section_54b_cortex_grid.R

source("shared/older_dyads.R")
source("shared/precision.R")
tables <- "54_tissue/tables"
folder <- "54_tissue/cortex"
input <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/ring_dna/geo")
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
manifest <- read.delim(file.path(tables,"gu_cortex_checked.tsv"))
auto <- paste0("chr",1:19)
libraries <- manifest[manifest$gsm %in% paste0("GSM",5005415:5005422), ]
genotype <- rep(c("WT","3a1KO","3a2KO","3a1dN"),each=2)
expected <- paste0(genotype,"_Cortex_BS_",1:2)
stopifnot(identical(libraries$title,expected),all(libraries$assembly=="mm9"),
          all(grepl("Cerebral cortex",libraries$sample)),all(grepl("postnatal day 21",libraries$sample)))
print(libraries[c("gsm","title","assembly")])
maps <- setNames(lapply(auto,read_dyad_map),auto)

# 1. The files give single-base, zero-based ratios, reported to thousandths.
# Keep absent calls as NA. A recorded zero remains an observation.
read_cortex <- function(i) {
  sample <- libraries$gsm[i]
  file <- file.path(input,libraries$file[i])
  if (file.size(file)!=libraries$size[i] || digest::digest(file=file,algo="sha256")!=libraries$sha256[i]) stop(sample," changed ratio file")
  x <- data.table::fread(file,header=FALSE,sep="\t",col.names=c("chrom","start","end","value"),
                         data.table=FALSE,showProgress=FALSE)
  stopifnot(all(x$end-x$start==1L),all(x$value>=0 & x$value<=1),
            max(abs(x$value*1000-round(x$value*1000)))<1e-6)
  by_chr <- split(seq_len(nrow(x)),x$chrom)
  values <- qc <- list()
  for (chr in auto) {
    map <- maps[[chr]]
    rows <- by_chr[[chr]]
    loc <- x$start[rows]
    stopifnot(length(loc)>0L,all(diff(loc)>0))
    ref <- match(loc,map$mm9)
    target <- map$index[ref]
    kept <- which(!is.na(target))
    stopifnot(!anyDuplicated(target[kept]),mean(!is.na(ref))>.999)
    v <- rep(NA_integer_,length(map$mm10))
    v[target[kept]] <- as.integer(round(1000*x$value[rows[kept]]))
    values[[chr]] <- v
    qc[[chr]] <- data.frame(gsm=sample,chrom=chr,total=length(rows),ref_CG=sum(!is.na(ref)),
       kept=length(kept),source_sum=sum(x$value[rows]),kept_sum=sum(x$value[rows[kept]]))
    stopifnot(sum(!is.na(v))==length(kept),abs(sum(v,na.rm=TRUE)/1000-qc[[chr]]$kept_sum)<1e-6)
  }
  cat(sample,nrow(x),"rows,",sum(vapply(values,function(v) sum(!is.na(v)),0L)),"mapped\n")
  list(values=values,qc=do.call(rbind,qc))
}
results <- parallel::mclapply(seq_len(nrow(libraries)),read_cortex,mc.cores=workers,mc.preschedule=FALSE)
failed <- which(!vapply(results,is.list,TRUE))
if (length(failed)) stop(libraries$gsm[failed[1]]," ",results[[failed[1]]])
write_precise(do.call(rbind,lapply(results,"[[","qc")),file.path(tables,"gu_cortex_by_chr.tsv"))

# 2. Determine joint support across all eight cortical libraries. The next
# section will also require agreement of the flanking bases across assemblies.
support <- list()
for (chr in auto) {
  v <- do.call(cbind,lapply(results,function(r) r$values[[chr]]))
  colnames(v) <- libraries$gsm
  complete <- complete.cases(v)
  support[[chr]] <- data.frame(chrom=chr,gsm=libraries$gsm,complete=sum(complete),n=nrow(v),
     observed=colSums(!is.na(v)),common_sum=colSums(v[complete, ])/1000,
     observed_sum=colSums(v,na.rm=TRUE)/1000,row.names=NULL)
  saveRDS(list(pos=maps[[chr]]$mm10,milli=v),file.path(folder,paste0(chr,".rds")))
}
joint <- do.call(rbind,support)
summary <- aggregate(cbind(complete,n,observed,common_sum,observed_sum)~gsm,joint,sum)
print(transform(summary,mean_observed=observed_sum/observed,mean_common=common_sum/complete))
write_precise(joint,file.path(tables,"gu_cortex_joint.tsv"))
cat("Matched cortical ratios saved in",folder,"\n")
