# 68_orientation/section_68no06_word_effects.R
# How broad is the directional pattern across individual 8-mers?
# Unit: an exact forward word in one measured mouse and one screen on chromosomes 5–19.
# Inputs: 68ns02 counts, 53d profile lookup, 53c individual substrate rates.
# Outputs: tables/context_matches.tsv.gz and context_scores.tsv.
# Working directory: research/R
# Rscript 68_orientation/section_68no06_word_effects.R

suppressPackageStartupMessages(library(dplyr))
source("68_orientation/oriented_rates.R")
profile <- read_preferences()
lab <- readRDS("53_sequence/tables/oxidation.rds")$rates
d <- tail_sites()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
words <- profile$words
opposite <- profile$complement+1L

# 1. Compare three ways of representing the mouse assay and the
# human TET2 first-step measurement. The latter is a separate assay.
# Use the smaller of a central 4-mer and its reverse for exclusions.
x <- sequence_matrix(profile,0:4095,"strand")
inner <- substr(words,3,6)
references <- data.frame(word=words,motif=pmin(inner,inner[opposite]),dA=x[,"A"],
                         combined=x[,"TM"],first=x[,"E1"])
activity <- as.matrix(lab[match(substr(words,2,7),lab$context),c("TM1","TM2")])
relative <- log(rowMeans(sweep(activity,2,colMeans(activity),"/")))
spread <- function(v) sqrt(mean((v-mean(v))^2))
stopifnot(max(abs((relative-relative[opposite])/spread(relative)-references$combined))<1e-10)
for (j in 1:2) {
  log_rate <- log(activity[,j])
  references[[paste0("TET",j)]] <- (log_rate-log_rate[opposite])/spread(log_rate)
}
write_precise(references,file.path(orientation_tables,"context_scores.tsv"))

# 2. Rebuild the ten-point other-mouse match directly at each site.
# Keep only shared cells before collapsing them to a word. The number
# of contributing sites differs from the matched weight of a word.
sets <- expand.grid(split=age_screens,sample=mouse_ids,stringsAsFactors=FALSE)
within_word <- function(j) {
  key <- sets$split[j]
  sample <- sets$sample[j]
  gain <- d$masks[,paste0("gain_",key)]
  loss <- d$masks[,paste0("loss_",key)]
  i <- which((gain | loss) & d$chrom>=5)
  code <- d$words[i]
  target <- observed_strands(d$raw,i,sample)
  ref <- observed_strands(d$raw,i,setdiff(mouse_ids,sample))
  avg <- (ref$plus[,c("T","H")]+ref$minus[,c("T","H")])/2
  decile <- floor(round(10*avg,10))
  decile[decile>=10L] <- 9L
  cell <- (code*10L+decile[,1])*10L+decile[,2]+1L
  n_gain <- tabulate(cell[gain[i]],409600L)
  n_loss <- tabulate(cell[loss[i]],409600L)
  shared <- pmin(n_gain,n_loss)
  weight <- shared[cell]/ifelse(gain[i],n_gain[cell],n_loss[cell])
  toward <- sign(references$dA[code+1L])
  delta <- 100*(target$plus-target$minus)*toward
  values <- delta[,c("T","M","H","failed")]
  colnames(values) <- c("T","M","H","fail")
  result <- references
  result$matched <- colSums(matrix(shared,nrow=100L))
  for (arm in orientation_arms) {
    keep <- weight>0 & d$masks[i,paste(arm,key,sep="_")]
    word <- code[keep]+1L
    denominator <- grouped_totals(word,cbind(w=weight[keep]),4096L)[,1]
    stopifnot(max(abs(denominator-result$matched))<1e-7)
    result[[paste0("n_",arm)]] <- tabulate(word,4096L)
    sums <- grouped_totals(word,weight[keep]*values[keep,],4096L)
    means <- sums/replace(denominator,denominator==0,NA_real_)
    result[paste(arm,colnames(means),sep="_")] <- means
  }
  observed <- result[result$matched>0,]
  cat(sample,key,nrow(observed),"shared words\n")
  data.frame(observed,sample,split=key)
}
parts <- parallel::mclapply(seq_len(nrow(sets)),within_word,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(sets$split[bad[1]]," ",parts[[bad[1]]])
matched <- bind_rows(parts)
print(filter(matched,word=="TCTCGTGT"))
write_precise(matched,file.path(orientation_tables,"context_matches.tsv.gz"))
cat("Saved",nrow(matched),"matched word comparisons in",orientation_tables,"\n")
