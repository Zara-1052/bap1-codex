# 65_histones/04_overlap/section_65u2_control_profiles.R
# Do the sequenced control libraries quantitatively match their DiffBind columns?
# Unit    A tested site by preparation, then a profile correlation.
# Inputs  65u fragment windows, 65t reports, the development and P12
#         normalized count CSVs and sample sheets, and 20a public labels.
# Outputs 65_histones/04_overlap/tables/controls/{normalized.rds,profiles.rds,
#         concentration.tsv.gz,count_correspondence.tsv,profiles.tsv.gz}.
# From research/R in mariner_env run
# Rscript 65_histones/04_overlap/section_65u2_control_profiles.R

source("shared/precision.R")
folder <- "65_histones/04_overlap/tables"
out <- file.path(folder,"controls")
reports <- readRDS(file.path(folder,"reports.rds"))
paths <- read.delim(file.path(folder,"sources.tsv"))
libraries <- read.delim(file.path(out,"libraries.tsv"))
public <- read.delim("20_fragments/tables/public_metadata.tsv")
sheet_dir <- "/data2/rs_256/workdir/DPA/samplesheets"
sheets <- c(Dev="H2AK119ub_ctrl_dev.csv",GenoEarly="P12_K119ubsamples_instance.csv")
groups <- c("Dev_early","Dev_late","GenoEarly","GenoLate")
chromosomes <- paste0("chr",c(1,5,12,19))
left <- 10000000L
right <- 15000000L
data.table::setDTthreads(1L)

# 1. Match laboratory counts by full coordinates. The report uses
# log2 of a group mean with a floor of one. The first calculation
# omitted the floor. Preserve its non-finite values alongside the fix.
address <- function(d) paste(d$chrom,d$start,d$end,sep="_")
read_normalized <- function(name) {
  sheet <- read.csv(file.path(sheet_dir,sheets[[name]]),fileEncoding="UTF-8-BOM")
  folder <- dirname(paths$path[paths$name==name])
  path <- list.files(folder,pattern="normalized_counts[.]csv$",full.names=TRUE)
  stopifnot(length(path)==1L)
  counts <- read.csv(path,check.names=FALSE)
  counts$chrom <- counts$seqnames
  d <- reports[[name]]
  index <- match(address(d),address(counts))
  if (anyNA(index)) {print(head(d[is.na(index),])); stop("Missing normalized count")}
  stopifnot(!anyDuplicated(address(d)),!anyDuplicated(address(counts)))
  matrix <- as.matrix(counts[index,sheet$SampleID])
  rownames(matrix) <- d$row
  rows <- lapply(unique(sheet$Condition),function(condition) {
    columns <- sheet$SampleID[sheet$Condition==condition]
    value <- rowMeans(matrix[,columns])
    observed <- d[[paste0("Conc_",condition)]]
    data.frame(assay=name,condition,row=d$row,mean=value,original=log2(value),
       floored=log2(pmax(value,1)),stored=observed,used_floor=value<1)
  })
  list(data=matrix,checks=do.call(rbind,rows),path=path)
}
normalized <- lapply(names(sheets),read_normalized)
names(normalized) <- names(sheets)
values <- do.call(rbind,lapply(normalized,"[[","checks"))
print(subset(values,used_floor))
stopifnot(all(abs(values$floored-values$stored)<1e-6))
write_precise(values,file.path(out,"concentration.tsv.gz"))
saveRDS(normalized,file.path(out,"normalized.rds"))

# 2. Count whole-span overlaps on all tested autosomal peaks wholly
# inside the four windows. These include repeated fragment endpoints.
# A matched chromosome alone is insufficient. Convert the start to BED.
regions <- function(name) {
  d <- reports[[name]]
  keep <- d$chrom %in% chromosomes & d$start>=left+1L & d$end<=right
  result <- d[keep,c("row","chrom","start","end","Fold")]
  result$start <- result$start-1L
  result
}
count_profile <- function(features,fragments) {
  result <- integer(nrow(features))
  for (chr in chromosomes) {
    selected <- features$chrom==chr
    y <- fragments[fragments$ch==as.integer(sub("^chr","",chr)),]
    starts <- sort(y$start,method="radix")
    ends <- sort(y$start+y$span,method="radix")
    result[selected] <- findInterval(features$end[selected],starts,left.open=TRUE)-
                        findInterval(features$start[selected],ends)
  }
  result
}
center <- function(x) {
  value <- log2(1+x)
  value-rowMeans(value)
}
profiles <- comparisons <- raw <- list()
for (group in groups) {
  name <- sub("_.*","",group)
  samples <- libraries$sample_sheet[libraries$group==group]
  features <- regions(name)
  matrix <- vapply(samples,function(s) {
    fragments <- readRDS(file.path(out,paste0(s,".rds")))$raw
    count_profile(features,fragments)
  },integer(nrow(features)))
  rownames(matrix) <- features$row
  # 3. For development and P12, compare each physical preparation
  # with every candidate column after subtracting each peak's mean.
  if (name!="GenoLate") {
    lab <- normalized[[name]]$data[as.character(features$row),samples,drop=FALSE]
    correlation <- cor(center(matrix),center(lab))
    print(correlation)
    comparisons[[group]] <- data.frame(group,raw=rep(samples,each=length(samples)),
               DPA=rep(samples,times=length(samples)),n=nrow(matrix),
               correlation=as.numeric(t(correlation)))
    profiles[[group]] <- list(features=features,raw=matrix,normalized=lab)
  } else {
    # 4. Only the group concentrations are available for adult
    # genotype. Equalize mean coverage across the 12 libraries, take
    # log2(1 + relative count) and then average within genotype.
    other <- public$run_accession[startsWith(public$public_name,"H2AK119ubLateMut")]
    stopifnot(length(other)==6L)
    mutants <- vapply(other,function(s) {
      count_profile(features,readRDS(file.path(out,paste0(s,"_mutant.rds"))))
    },integer(nrow(features)))
    matrix <- cbind(matrix,mutants)
    standardized <- log2(1+sweep(matrix,2,colMeans(matrix),"/")*100)
    ctrl <- rowMeans(standardized[,seq_along(samples)])
    mut <- rowMeans(standardized[,length(samples)+seq_along(other)])
    d <- reports$GenoLate[features$row,]
    stopifnot(identical(features$row,d$row))
    labels <- c("control","mutant","mutant_minus_control")
    rho <- c(cor(ctrl,d$Conc_ctrl,method="spearman"),cor(mut,d$Conc_mut,method="spearman"),
             cor(mut-ctrl,d$Fold,method="spearman"))
    comparisons[[group]] <- data.frame(group,raw=labels,DPA=labels,n=nrow(features),correlation=rho)
    print(comparisons[[group]])
    profiles[[group]] <- list(features=features,raw=matrix,standardized=standardized,ctrl=ctrl,mut=mut)
  }
  raw[[group]] <- data.frame(group,sample=rep(colnames(matrix),each=nrow(matrix)),
       row=rep(features$row,times=ncol(matrix)),counts=as.vector(matrix))
}
write_precise(do.call(rbind,comparisons),file.path(out,"count_correspondence.tsv"))
write_precise(do.call(rbind,raw),file.path(out,"profiles.tsv.gz"))
saveRDS(profiles,file.path(out,"profiles.rds"))
cat("Saved group concentrations, per-window counts and correlations in",out,"\n")
