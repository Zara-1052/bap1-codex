# 68_rank/section_68nr01_word_anchors.R
# Could each 8-mer have its own measurement bias on each strand?
# Unit: one oriented word in a reference or trajectory group, per chromosome, depth and mouse.
# Inputs: 68ns01 linked site counts and all four age assignments.
# Outputs: words/chr*.rds and tables/rank_files.tsv.
# Working directory: research/R
# Rscript 68_rank/section_68nr01_word_anchors.R

source("68_rank/reference_groups.R")
dir.create("68_rank/words",recursive=TRUE,showWarnings=FALSE)
dir.create(rank_tables,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
depths <- c(5L,1L)
age_columns <- as.vector(outer(c("gain","loss"),age_screens,paste,sep="_"))

# 1. Exclude every gain and loss from the reference groups, across
# all four screens. Separate the anchor assignment from measurement.
word_summary <- function(chr) {
  d <- linked_chrom(chr)
  age <- d$masks[d$region,age_columns,drop=FALSE]
  outside <- rowSums(age)==0
  counts <- mouse_counts(d$raw)
  valid <- lapply(1:2,function(j) rank_levels(counts[,j,,],"valid"))
  result <- array(0,c(2,2,length(rank_names),4096,9),
             dimnames=list(mouse_ids,as.character(depths),rank_names,NULL,rank_fields))
  for (mouse in 1:2) {
    other <- valid[[3-mouse]]
    quiet <- other[,"Tmean"]<=.2
    methyl <- other[,"Tmean"]>=.8 & other[,"Hmean"]<=.05
    rich <- other[,"Hmean"]>=.15 & !quiet & !methyl
    anchors <- cbind(quiet,methyl,rich & other[,"dH"]<= -.10,rich & other[,"dH"]>=.10) & outside
    stopifnot(max(rowSums(anchors))==1L)
    labels <- cbind(anchors,age)

    # 2. Sum four measurements per word, separately with all
    # tabulated calls and valid DNA calls as denominators.
    observed <- cbind(1,rank_levels(counts[,mouse,,],"reported"),valid[[mouse]])
    for (depth in depths) {
      eligible <- usable_sites(d$region,d$minimum>=depth)
      for (k in seq_along(rank_names)) {
        i <- which(eligible & labels[,k])
        result[mouse,as.character(depth),k,,] <- grouped_totals(d$words[i]+1L,observed[i,],4096)
      }
    }
  }
  path <- rank_file(chr)
  saveRDS(result,path)
  cat(chr,"anchors in CBM2 at depth 5",rowSums(result[1,1,1:4,,"n"]),"\n")
  data.frame(chrom=chr,bytes=file.size(path),sha256=digest::digest(file=path,algo="sha256"))
}
records <- parallel::mclapply(autosomes,word_summary,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(records,is.data.frame,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",records[[bad[1]]])
write_precise(dplyr::bind_rows(records),file.path(rank_tables,"rank_files.tsv"))
cat("Saved word counts and sufficient statistics in 68_rank/words\n")
