# 56_flanks/section_56fl01_site_weights.R
# Which strand measurements can distinguish individual bases from a whole-word preference?
# Unit: one CpG per animal in a gain or loss window, with two measured sides.
# Inputs: 56h assay-specific counts and panel of 1,019,291 normal tail positions.
# Outputs: 56_flanks/tables/words_<study>.rds and flank_basis_support.tsv.gz.
# Working directory: research/R
# Rscript 56_flanks/section_56fl01_site_weights.R

suppressPackageStartupMessages(library(dplyr))
source("56_flanks/flank_inputs.R")
dir.create(flank_tables,recursive=TRUE,showWarnings=FALSE)
panel <- paired_panel()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. The first seven-week WGBS mouse needs a measured fraction on
# both sides and the other three animals must also cover this CpG.
# Inspect the written word, its genomic position and each contributing side.
first <- flank_panel(panel,"WGBS")
joint <- first$eligible & minimum_count(first$depth)>0L
i <- which(joint & panel_mask(panel,"gain","11"))
words <- read_preferences()$words
print(head(data.frame(chrom=panel$chrom[i],pos=panel$pos[i],word=words[panel$code[i]+1L],
                      first$rate[i,1,],forward_only=first$rate[i,1,1]*(1-first$rate[i,1,2]))))
print(head(flank_words(panel$code[i],first$rate[i,1,],panel$chrom[i])))

# 2. The pilot has uneven depth. Use each measured mouse's sites in
# the held-out pair. He and Li use either one or three calls on every
# strand. Nanopore carries the coverage test from 56c plus support
# in both mice. T, H and T minus H are separate outcomes.
measure_assay <- function(stage) {
  study <- flank_panel(panel,stage)
  threshold <- if (stage %in% paired_stages) c(standard=1L,deep=3L) else c(standard=1L)
  stopifnot(all(is.finite(study$rate)==(study$depth>0L)))
  counts <- rows <- histograms <- list()
  for (depth in names(threshold)) {
    covered <- study$eligible & minimum_count(study$depth)>=threshold[depth]
    for (group in c("gain","loss")) for (screen in age_screens) {
      selected <- panel_mask(panel,group,screen)
      samples <- flank_mice(stage,screen)
      for (sample in names(samples)) {
        k <- samples[sample]
        eligible <- covered
        if (stage=="pilot") {
          stopifnot(dimnames(study$rate)[[2]][k]==sample)
          eligible <- rowSums(study$depth[,k,]>0)==2L
        }
        i <- which(eligible & selected)
        p <- study$rate[i,k,]
        ch <- panel$chrom[i]
        cells <- flank_words(panel$code[i],p,ch)
        # The original support table added the two signs separately
        # in chromosome then word order. Preserve that binary64 order.
        ordered <- cells[order(as.integer(rownames(cells))),c("forward","reverse")]
        total <- rowsum(ordered,rep(1L,nrow(ordered)))
        j <- length(rows)+1L
        counts[[j]] <- data.frame(dataset=stage,depth,group,split=screen,sample,
              sites=length(i),discordant=sum(total),mean_t=100*mean(p),
              strand_depth=mean(study$depth[i,k,]),min_chr_omission=length(i)-max(tabulate(ch,19L)))
        rows[[j]] <- i
        histograms[[j]] <- cells
      }
    }
  }
  support <- bind_rows(counts)
  stopifnot(!anyDuplicated(support[flank_tags]))
  saveRDS(list(support=support,sites=rows,histograms=histograms),
            file.path(flank_tables,paste0("words_",stage,".rds")))
  cat(stage,nrow(support),"sets of word counts\n")
  support
}
by_study <- parallel::mclapply(flank_studies,measure_assay,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(by_study,is.data.frame,TRUE))
if (length(bad)) stop(flank_studies[bad[1]]," ",by_study[[bad[1]]])
counts <- bind_rows(by_study)
print(counts %>% group_by(dataset,depth) %>% summarise(minimum=min(sites),maximum=max(sites),.groups="drop"))
write_precise(counts,file.path(flank_tables,"flank_basis_support.tsv.gz"))
cat(nrow(counts),"mouse-by-screen observations saved in",flank_tables,"\n")
