# 59_cerebellar_dnmt/section_59dn09_reverse_lookup.R
# Can we reproduce the sparse measurements by mapping back from the mm10 targets?
# Unit: a plus or minus strand at one of the evaluated chr10 CpGs.
# Inputs: 59dn01 chr10, 46d reciprocal map, 56ga01 source files and workbook.
# Outputs: 59_cerebellar_dnmt/tables/source_check.tsv and chromosome10_targets.rds.
# Working directory: research/R
# Rscript 59_cerebellar_dnmt/section_59dn09_reverse_lookup.R

suppressPackageStartupMessages(library(dplyr))
source("59_cerebellar_dnmt/cerebellar_profiles.R")
chr <- "chr10"
panel <- dnmt_panel(chr)
lift <- readRDS(file.path("46_ring_dna/maps",paste0(chr,".rds")))$reciprocal
manifest <- read.delim(file.path(gabel_tables,"gabel_inputs.tsv"))[1:5,]
paper <- file.path(gabel_directory,basename(manifest$paper[1]))
stopifnot(file_sha(paper)==manifest$hash_paper[1])
book <- readxl::read_excel(paper,sheet="Dnmt3a cKO_Bisulfite-seq_Reads",range="D4:D7",
                           col_names=FALSE,.name_repair="minimal")
data.table::setDTthreads(1L)

# 1. Start at every measured mm10 dyad and predict the exact source
# position for both sides. At an inverted segment the forward direction
# in mm10 is on G in the older assembly. Input positions are one-based.
map <- lift[match(panel$pos,lift$mm10),]
reverse <- map$strand=="-"
stopifnot(!anyNA(map$mm10),all(map$mm10==panel$pos),any(reverse))
target <- rbind(data.frame(site=seq_along(reverse),p=map$mm9+1L+reverse,
                 base=ifelse(reverse,"G","C"),side=1L),
               data.frame(site=seq_along(reverse),p=map$mm9+2L-reverse,
                 base=ifelse(reverse,"C","G"),side=2L))
stopifnot(!anyDuplicated(target$p))
print(head(target[reverse[target$site],]))
saveRDS(target,file.path(dnmt_tables,"chromosome10_targets.rds"))

# 2. Read each original file again. Match on position and base.
# Several source rows may enter one strand in the eight-week sample.
# For the four older libraries retain the whole-source total as well.
check_library <- function(j) {
  sample <- dnmt_names[j]
  path <- file.path(gabel_directory,manifest$name[j])
  stopifnot(file_sha(path)==manifest$sha256[j])
  read <- gzfile(path,"rt")
  on.exit(close(read))
  pieces <- list()
  all_m <- all_n <- 0
  repeat {
    lines <- readLines(read,n=500000L,warn=FALSE)
    if (!length(lines)) break
    if (j==5L) lines <- lines[startsWith(lines,paste0(chr,"\t"))]
    if (!length(lines)) next
    data <- data.table::fread(text=paste(lines,collapse="\n"),sep="\t",header=FALSE,nThread=1L,
            select=c(1L,2L,3L,7L,8L),col.names=c("chrom","base","p","m","n"),data.table=FALSE)
    all_m <- all_m+sum(data$m)
    all_n <- all_n+sum(data$n)
    local <- data[data$chrom==chr,]
    if (nrow(local)) pieces[[length(pieces)+1L]] <- local
  }
  records <- bind_rows(pieces)
  placed <- inner_join(target,records,by=c("p","base"),relationship="one-to-many")
  n <- length(panel$pos)
  index <- placed$site+(placed$side-1L)*n
  merged <- rowsum(as.matrix(placed[c("m","n")]),index,reorder=FALSE)
  measured <- as.integer(rownames(merged))
  restored <- matrix(0,2L*n,2L)
  restored[measured,] <- merged
  previous <- panel$g[,j,,]
  dim(restored) <- dim(previous)
  if (any(previous!=restored)) {
    print(head(which(previous!=restored,arr.ind=TRUE)))
    stop(sample," reverse-lookup mismatch")
  }
  flipped <- sum(reverse[placed$site[match(measured,index)]])
  stopifnot(flipped>0)
  result <- data.frame(sample,evaluated_dyads=n,mapped_rows=nrow(placed),measured_strands=nrow(merged),
           inverted_measured=flipped,plus=sum(previous[,1,2]>0),minus=sum(previous[,2,2]>0))
  if (j<=4L) {
    result <- data.frame(result,observed=all_m/all_n,reported=book[[1]][j],total_m=all_m,total_n=all_n)
    stopifnot(abs(result$observed-result$reported)<5.1e-7)
  }
  print(result)
  result
}
summary <- bind_rows(lapply(seq_along(dnmt_names),check_library))
write_precise(summary,file.path(dnmt_tables,"source_check.tsv"))
cat(sum(summary$inverted_measured),"inverted strand observations checked in",dnmt_tables,"\n")
