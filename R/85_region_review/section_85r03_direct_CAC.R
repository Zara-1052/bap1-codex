# 85_region_review/section_85r03_direct_CAC.R
# Do direct reads of the tracks support the CAC comparison?
# Unit: a protected CAC on either strand of a sampled mm10 25 kb bin.
# Inputs: 66d1 file key, 80f regional grid, the two deep genotype tracks,
#         eight male pilot BigWigs and genome FASTA.
# Outputs: 85_region_review/tables/{cac_recount.tsv,cac_extended.tsv,
#          cac_pairs.tsv,cac_positions.rds,cac_tracks.tsv}
# Working directory: research/R
# Rscript 85_region_review/section_85r03_direct_CAC.R

suppressPackageStartupMessages(library(dplyr))
source("85_region_review/regional_measurements.R")
source("shared/measurements.R")
dir.create(region_tables,recursive=TRUE,showWarnings=FALSE)
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
genome <- file.path(work,"reference_data/mm10.fa")
ucsc <- file.path(Sys.getenv("MARINER",file.path(work,"environments/mariner_env")),"bin/bigWigToBedGraph")
pilot <- read.delim("66_noncg/tables/pilot_inputs.tsv")
x <- regional_data()
data.table::setDTthreads(1L)

# 1. Select five bins per autosome by location. The historical direct
# check required CAC measurements in both pilots. The later regression
# also requires CC, but that condition does not enter this sampling.
eligible <- x %>% filter(valid,is.finite(wgbs_CAC),is.finite(emseq_CAC)) %>%
           arrange(chrom,start,.locale="C")
candidates <- split(eligible,factor(eligible$chrom,levels=sort(autosomes,method="radix")))
chosen <- bind_rows(lapply(candidates,function(d) d[1L+floor(seq(0,nrow(d)-1L,length.out=5L)), ]))
stopifnot(nrow(chosen)==95L,!anyDuplicated(chosen[regional_keys]),all(file.size(pilot$path)==pilot$size))
paths <- c(ctrl=file.path(repos,"new/noncg-combined/nonCG_ctrl.bw"),
           mut=file.path(repos,"new/noncg-combined/nonCG_mut.bw"),setNames(pilot$path,pilot$track))
stopifnot(length(paths)==10L,file.exists(paste0(genome,".fai")),file.exists(ucsc))
print(head(chosen[c(regional_keys,"emseq_CAC","wgbs_CAC")]))
write_precise(data.frame(track=names(paths),path=paths,size=file.size(paths)),file.path(region_tables,"cac_tracks.tsv"))

# 2. Include overlapping motifs, for example CACAC. The reverse
# strand's C is the last G of GTG. With two bases of left padding
# this is exactly the zero-based start of the matched triplet.
bounds <- GenomicRanges::GRanges(chosen$chrom,IRanges::IRanges(chosen$start-1L,chosen$end+2L))
reference <- toupper(as.character(Rsamtools::scanFa(genome,param=bounds)))
cac <- function(sequence) {
  stopifnot(nchar(sequence)==25004L)
  plus <- gregexpr("(?=CAC)",sequence,perl=TRUE)[[1]]-3L
  minus <- gregexpr("(?=GTG)",sequence,perl=TRUE)[[1]]-1L
  pos <- c(plus,minus)
  sort(pos[pos>=0L & pos<25000L])
}
indices <- lapply(reference,cac)
print(head(data.frame(chrom=chosen$chrom[1],pos=chosen$start[1]+indices[[1]])))
saveRDS(Map("+",chosen$start,indices),file.path(region_tables,"cac_positions.rds"))

# 3. The original review skipped pilot WGBS on chr10–19 because of
# a BigWig index problem. Keep those missing entries in the recount.
# A separate check queries the same intervals with the alternate UCSC
# reader used for those chromosomes in 66d2.
ucsc_values <- function(path,chr,a,b,index) {
  args <- c(paste0("-udcDir=",tempdir()),paste0("-chrom=",chr),paste0("-start=",a),
            paste0("-end=",b),path,"stdout")
  lines <- system2(ucsc,shQuote(args),stdout=TRUE)
  stopifnot(length(lines)>0L,is.null(attr(lines,"status")))
  rows <- data.table::fread(text=paste(lines,collapse="\n"),header=FALSE,data.table=FALSE,
                            col.names=c("chrom","start","end","value"))
  stopifnot(all(rows$chrom==chr),all(rows$end>rows$start),all(diff(rows$start)>0))
  p <- index+a
  j <- findInterval(p,rows$start)
  in_run <- j>0L & p<rows$end[pmax(1L,j)]
  observed <- rep(NA_real_,length(index))
  observed[in_run] <- float32(rows$value[j[in_run]])
  observed
}
bw <- reticulate::import("pyBigWig",convert=FALSE)
readers <- lapply(paths,bw$open)
read_region <- function(i) {
  region <- chosen[i, ]
  index <- indices[[i]]
  chr <- region$chrom
  a <- region$start
  b <- region$end
  alternate <- startsWith(names(paths),"wgbs") & region$chr_n>=10L
  values <- lapply(seq_along(paths),function(j) {
    if (alternate[j]) return(ucsc_values(paths[j],chr,a,b,index))
    y <- readers[[j]]$values(chr,as.integer(a),as.integer(b),numpy=TRUE)
    array_from_file(y)[index+1L]
  })
  names(values) <- names(paths)
  # Every pilot pair uses its own common positions. Average the four
  # observed pair differences, keeping the donor reuse explicit.
  estimate <- function(ctrl,mut) {
    delta <- values[[mut]]-values[[ctrl]]
    valid <- is.finite(delta)
    if (!any(valid)) stop(chr," ",a," no CAC in ",ctrl," and ",mut)
    data.frame(chrom=chr,start=a,ctrl,mut,n=sum(valid),effect=100*mean(delta[valid]))
  }
  deep <- estimate("ctrl","mut")
  stopifnot(deep$n==region$all_CAC_n)
  pairs <- list(deep)
  fields <- data.frame(region[regional_keys],n_CAC_reference=length(index),
              deep_n=deep$n,deep=deep$effect,deep_reference=region$all_CAC_diff)
  for (method in c("emseq","wgbs")) {
    controls <- grep(paste0("^",method,"_ctrl"),names(values),value=TRUE)
    mutants <- grep(paste0("^",method,"_mut"),names(values),value=TRUE)
    results <- list()
    for (control in controls) for (mutant in mutants)
      results[[length(results)+1L]] <- estimate(control,mutant)
    d <- bind_rows(results)
    stopifnot(nrow(d)==4L)
    fields[[method]] <- mean(d$effect)
    fields[[paste0(method,"_reference")]] <- region[[paste0(method,"_CAC")]]
    pairs[[method]] <- d
  }
  list(row=fields,pairs=bind_rows(pairs),other=any(alternate))
}
results <- tryCatch(lapply(seq_len(nrow(chosen)),read_region),
           finally=invisible(lapply(readers,function(bw) bw$close())))
all_regions <- bind_rows(lapply(results,"[[","row"))
pairs <- bind_rows(lapply(results,"[[","pairs"))
extra <- vapply(results,"[[",TRUE,"other")
original <- all_regions
original[extra,c("wgbs","wgbs_reference")] <- NA_real_
print(head(all_regions[extra, ]))
cat(sum(extra),"additional UCSC reads with maximum difference",
    max(abs(all_regions$wgbs[extra]-all_regions$wgbs_reference[extra])),"points\n")
write_precise(original,file.path(region_tables,"cac_recount.tsv"))
write_precise(all_regions,file.path(region_tables,"cac_extended.tsv"))
write_precise(pairs,file.path(region_tables,"cac_pairs.tsv"))
cat(nrow(all_regions),"locations and",nrow(pairs),"pair comparisons in",region_tables,"\n")
