# 68_pairs/section_68nd03_simultaneous_signs.R
# At how many individual sites do the two mice show both predicted signs?
# Unit: one dyad with a TET score gap of at least one oriented SD.
# Inputs: 68ns01 counts, 53d scores and the shifted sequence control.
# Outputs: tables/cooccurrence_chrom.tsv.gz and loss_signs_11.tsv.gz.
# Working directory: research/R
# Rscript 68_pairs/section_68nd03_simultaneous_signs.R

source("68_pairs/joint_signs.R")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
dir.create(pair_tables,showWarnings=FALSE)
data.table::setDTthreads(1L)
profile <- read_preferences()
screens <- nano_screens[nano_screens$group %in% main_groups,]

# 1. Choose the strong orientation without looking at the strand
# counts. Compare the same score rule at the shifted position.
common_signs <- function(chr) {
  d <- linked_chrom(chr)
  good <- eligible_cpgs(d,"primary",profile)
  results <- list()
  for (label in c("TM","shifted_TM")) {
    code <- if (label=="TM") d$words else d$shift
    score <- sequence_matrix(profile,code,"strand")[,"TM"]
    i <- which(good & abs(score)>=1)
    signs <- observed_signs(d$raw,i,score)
    g <- d$region[i]
    if (label=="TM") {
      loss <- which(d$masks[g,"loss_11"])
      example <- data.frame(chrom=chr,start=d$start[g[loss]],pos=d$pos[i[loss]],
                gap=score[i[loss]],minimum=signs$n[loss],
                H2=signs$h[loss,1],share2=signs$share[loss,1],
                H3=signs$h[loss,2],share3=signs$share[loss,2])
    }
    # 2. Require both shares to exist in both mice. A second minimum
    # of five modified calls on each side tests depth sensitivity.
    for (j in seq_len(nrow(screens))) {
      inside <- d$masks[g,screens$mask[j]]
      for (depth in c(1L,5L)) {
        eligible <- inside & signs$n>=depth
        counts <- joint_table(signs$h[eligible,,drop=FALSE],signs$share[eligible,,drop=FALSE])
        results[[length(results)+1L]] <- data.frame(chrom=chr,group=screens$group[j],
                  split=screens$split[j],score=label,min_mod=depth,n=sum(eligible),strong=sum(inside),
                  tiles=length(unique(g[eligible])),as.list(counts),check.names=FALSE)
      }
    }
  }
  cat(chr,nrow(example),"strong loss dyads before the share filter\n")
  list(example=example,counts=dplyr::bind_rows(results))
}
pieces <- parallel::mclapply(autosomes,common_signs,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(pieces,is.list,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",pieces[[bad[1]]])
examples <- dplyr::bind_rows(lapply(pieces,"[[","example"))
counts <- dplyr::bind_rows(lapply(pieces,"[[","counts"))
qualified <- subset(examples,minimum>=1)
print(with(qualified,table(H2<0 & share2>0,H3<0 & share3>0)))
write_precise(examples,file.path(pair_tables,"loss_signs_11.tsv.gz"))
write_precise(counts,file.path(pair_tables,"cooccurrence_chrom.tsv.gz"))
cat("Saved",nrow(counts),"chromosome tables in",pair_tables,"\n")
