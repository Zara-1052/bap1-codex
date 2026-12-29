# 56_cortex/section_56cx02_strand_measurements.R
# Do the two cortical strands change differently at each stage?
# Unit: an eligible position in one tissue-defined set, split and depth rule.
# Inputs: 56cx01 strand arrays and windows, 53d score profiles.
# Outputs: 56_cortex/contributions/chr*.rds and tables/cortical_design.tsv.gz,
# cortical_numerators.tsv.gz and cortical_gram.rds.
# Working directory: research/R
# Rscript 56_cortex/section_56cx02_strand_measurements.R

suppressPackageStartupMessages(library(dplyr))
source("56_cortex/cortical_sums.R")
dir.create(cortex_sums,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. Inspect the first cortical gain on chr19 where every strand
# has a measurement. The four outcomes use controls withheld from
# classification. Look at both counts and fractions before modeling.
example <- cortical_calls("chr19")
age <- cortex_flags(example,"cortex","gain","11")
eligible <- cortical_eligible(example$calls)
i <- which(age[example$sites$region] & example$screen$valid & eligible$paired1)
print(example$sites[head(i),])
print(example$calls[i[1],,,])
means <- cortical_means(per_animal(example$calls)$rate,cortical_roles("11")$test)
print(head(100*(means$forward[i,]-means$reverse[i,])))

# 2. Each cortical or cerebellar assignment can be crossed with all
# three depth rules. Even P39-only analysis retains the early screening
# requirement. Compare the whole set with the four thresholded subsets.
measure_chromosome <- function(chr) {
  data <- cortical_calls(chr)
  coverage <- cortical_eligible(data$calls)
  rate <- per_animal(data$calls)$rate
  scores <- cortex_scores(data$sites)
  meta <- counts <- sites <- grams <- list()
  for (split in age_screens) {
    measured <- cortical_means(rate,cortical_roles(split)$test)
    for (tissue in label_sources) for (group in cortex_groups) {
      window <- cortex_flags(data,tissue,group,split)
      eligible <- window[data$sites$region] & data$screen$valid
      for (rule in cortex_depth) {
        i <- which(eligible & coverage[[rule]])
        n_windows <- length(unique(data$sites$region[i]))
        tags <- data.frame(chrom=chr,group,split,tissue,rule,windows=sum(window),
                         covered_windows=n_windows,sites=length(i))
        if (length(i)<12L) {print(tags);stop("Insufficient observations")}
        compare <- chr %in% c("chr1","chr19") && group=="gain"
        z <- cortical_contribution(i,measured,scores,rule=="P39only",compare)
        j <- length(meta)+1L
        meta[[j]] <- data.frame(tags,mode="fit")
        counts[[j]] <- data.frame(tags[rep(1,nrow(z$levels)),],z$levels,row.names=NULL)
        sites[[j]] <- i
        grams[[j]] <- z$gram
      }
    }
  }
  result <- list(design=bind_rows(meta),numerators=bind_rows(counts),gram=simplify2array(grams))
  saveRDS(list(design=result$design,indices=sites,direction=scores$direction),
             file.path(cortex_sums,paste0(chr,".rds")))
  cat(chr,length(grams),"designs, each with four oriented subsets\n")
  result
}
parts <- parallel::mclapply(autosomes,measure_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",parts[[bad[1]]])

# 3. Each zero-based index points to the corresponding cross-product
# matrix. Record window counts before selecting a preferred orientation.
design <- bind_rows(lapply(parts,"[[","design"))
design$index <- seq_len(nrow(design))-1L
terms <- bind_rows(lapply(parts,"[[","numerators"))
gram <- array(unlist(lapply(parts,"[[","gram"),use.names=FALSE),c(11L,11L,nrow(design)))
stopifnot(all(gram[1,1,]==design$sites),!anyDuplicated(design[c("chrom",cortical_key)]),
          !anyDuplicated(terms[c("chrom",cortical_key)]))
print(design %>% filter(group=="gain",rule=="paired1") %>% group_by(tissue,split) %>%
    summarise(sites=sum(sites),windows=sum(covered_windows),.groups="drop"))
saveRDS(gram,file.path(cortex_tables,"cortical_gram.rds"))
write_precise(design,file.path(cortex_tables,"cortical_design.tsv.gz"))
write_precise(terms,file.path(cortex_tables,"cortical_numerators.tsv.gz"))
cat(nrow(design),"moment matrices and",nrow(terms),"numerators in",cortex_tables,"\n")
