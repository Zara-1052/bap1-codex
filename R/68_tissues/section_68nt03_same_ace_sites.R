# 68_tissues/section_68nt03_same_ace_sites.R
# Do neuronal and ESC ACE signals follow the cerebellar association at the same sites?
# Unit: a positioned strand or dyad with coverage in all three ACE maps and four nanopore runs.
# Inputs: 68nt02 strand counts, 68ns01 linked panel and 53d sequence definitions.
# Outputs: tables/ace_index.tsv and ace_moments.rds.
# Working directory: research/R
# Rscript 68_tissues/section_68nt03_same_ace_sites.R

source("68_tissues/shared_assays.R")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
profile <- read_preferences()
words <- profile$words
word_group <- list(same_4mer=substr(words,3,6),same_6mer=substr(words,2,7),same_8mer=words)
stopifnot(all(vapply(word_group,function(x) length(unique(x)),1L)==c(16L,256L,4096L)))
sets <- nano_screens[nano_screens$group %in% key_groups,]

# 1. Join the aligned ACE numerators at the exact positions that
# entered the laboratory screen. Require coverage on all six ACE
# strands. The relaxed rule applies only to the all-window population.
collect_assays <- function(chr) {
  d <- linked_chrom(chr)
  calls <- joint_ace(chr,d$index)
  minimum <- smallest_depth(calls[,,,2])
  rows <- products <- list()
  for (cutoff in c(5L,1L)) {
    eligible <- usable_sites(d$region,d$minimum>=5 & minimum>=cutoff)
    for (j in seq_len(nrow(sets))) {
      group <- sets$group[j]
      key <- sets$split[j]
      if (cutoff==1L && group!="all") next
      i <- which(eligible & d$masks[d$region,sets$mask[j]])
      if (!length(i)) next
      strands <- assay_measurements(d$raw,calls,i)
      g <- d$region[i]

      # 2. Centering between CpGs removes a tile mean. Differencing
      # strands removes a dyad mean. A separate comparison removes the
      # oriented 4-, 6- or 8-base context from each strand difference.
      for (kind in c("dyad","strand")) {
        x <- assay_predictors(d,profile,i,kind)
        if (kind=="dyad") {
          y <- (strands$plus+strands$minus)/2
          methods <- "within_tile"
        } else {
          y <- strands$plus-strands$minus
          methods <- if (group=="all") assay_methods[-1] else "same_dyad"
        }
        for (method in methods) {
          context <- word_group[[method]][d$words[i]+1L]
          m <- assay_moments(x,y,g,method,context)
          tiles <- 1L+sum(diff(g)!=0L)
          stopifnot(abs(m$sums[1]-tiles)<1e-6)
          rows[[length(rows)+1L]] <- data.frame(chrom=chr,cutoff,group,split=key,method,dyads=length(i),tiles)
          products[[length(products)+1L]] <- m
        }
      }
    }
  }
  cat(chr,length(products),"cross-assay comparisons\n")
  list(meta=dplyr::bind_rows(rows),products=products)
}
parts <- parallel::mclapply(autosomes,collect_assays,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",parts[[bad[1]]])
index <- dplyr::bind_rows(lapply(parts,"[[","meta"))
products <- unlist(lapply(parts,"[[","products"),recursive=FALSE,use.names=FALSE)
stopifnot(nrow(index)==length(products),!anyDuplicated(index[1:5]))
print(head(index))
write_precise(index,file.path(tissue_tables,"ace_index.tsv"))
saveRDS(list(index=index,products=products),file.path(tissue_tables,"ace_moments.rds"))
cat("Saved",nrow(index),"shared-subset index rows and cross-products in",tissue_tables,"\n")
