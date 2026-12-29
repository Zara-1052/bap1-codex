# 68_odds/section_68od02_product_check.R
# Does subtracting same-chromosome products reproduce every allowed site pair?
# Unit: a synthetic CpG or an enumerated gain-loss pair in a fixed simulation.
# Inputs: 53d score classifications. No real outcome enters the draws.
# Outputs: tables/{validation_sites.tsv.gz,validation_products.tsv} and historical/first_fixture.tsv.
# Working directory: research/R
# Rscript 68_odds/section_68od02_product_check.R

source("68_odds/discordant_products.R")
dir.create("68_odds/historical",showWarnings=FALSE)
profile <- read_preferences()
classes <- word_classes(profile)
seed <- 640829L
n <- 3600L
np <- reticulate::import("numpy",convert=FALSE)
r <- reticulate::py_to_r
# 1. The initial fixture used only words 0 to 95. It contains no
# strong TM example. Keep this failure separate from the real sites.
first <- data.frame(code=0:95,word=profile$words[1:96],
           sapply(classes,function(x) x$use[1:96]))
print(colSums(first[names(classes)]))
stopifnot(!any(first$TM))
write_precise(first,"68_odds/historical/first_fixture.tsv")

# 2. Regenerate the replacement fixture with the same integer generator
# and seed, drawing 16 words for each direction and each score rule.
rng <- np$random$default_rng(seed)
chosen <- list()
for (set in classes) for (side in c(FALSE,TRUE)) {
  available <- which(set$use & set$flip==side)-1L
  chosen[[length(chosen)+1L]] <- as.integer(r(rng$choice(available,16L,replace=FALSE)))
}
words <- sort(unique(unlist(chosen)))
word <- as.integer(r(rng$choice(words,n)))
loss <- as.logical(r(rng$integers(0L,2L,n)))
chrom <- 1L+as.integer(r(rng$integers(0L,4L,n)))
raw <- r(rng$integers(2L,25L,size=list(n,4L,2L,7L)))
dimnames(raw) <- list(NULL,nano_ids,c("plus","minus"),nano_fields)
write_precise(data.frame(word,loss,chrom,matrix(raw,nrow=n)),file.path(odds_tables,"validation_sites.tsv.gz"))
cells <- shared_word_totals(word,loss,chrom,discordant_calls(raw),4L)
results <- list()

# 3. Construct pairs directly. For each possible preferred strand,
# choose the high-preference preparation before computing probabilities.
direct_products <- function(row,mouse,tech,side) {
  high <- raw[row,2L*(mouse-1L)+tech,side,1:3,drop=FALSE]
  low <- raw[row,2L*(mouse-1L)+3L-tech,3L-side,1:3,drop=FALSE]
  dim(high) <- dim(low) <- c(length(row),3L)
  high <- high/rowSums(high)
  low <- low/rowSums(low)
  h <- high[,1]
  l <- low[,1]
  list(p=cbind((h+high[,2])*low[,3],h*low[,2],h*(1-l)),
       q=cbind((l+low[,2])*high[,3],l*high[,2],l*(1-h)))
}
for (omit in c(0L,3L)) {
  fast <- different_chromosomes(cells,omit,classes)
  fast$direct_num <- fast$direct_den <- 0
  for (group in names(classes)) {
    set <- classes[[group]]
    selected <- words[set$use[words+1L]]
    top <- bottom <- array(0,c(2,2,3))
    for (code in selected) {
      gain <- which(word==code & !loss & chrom!=omit)
      lost <- which(word==code & loss & chrom!=omit)
      pairs <- which(outer(chrom[gain],chrom[lost],"!="),arr.ind=TRUE)
      if (!nrow(pairs)) next
      side <- 1L+as.integer(set$flip[code+1L])
      for (mouse in 1:2) for (tech in 1:2) {
        a <- direct_products(gain[pairs[,1]],mouse,tech,side)
        b <- direct_products(lost[pairs[,2]],mouse,tech,side)
        common <- min(length(gain),length(lost))
        top[mouse,tech,] <- top[mouse,tech,]+common*colMeans(a$p*b$q)
        bottom[mouse,tech,] <- bottom[mouse,tech,]+common*colMeans(a$q*b$p)
      }
    }
    for (i in which(fast$group==group)) {
      j <- match(fast$sample[i],mouse_ids)
      channel <- match(fast$channel[i],odds_channels)
      role <- match(fast$role[i],technical_roles)
      reps <- if (role==3L) 1:2 else role
      fast$direct_num[i] <- mean(top[j,reps,channel])
      fast$direct_den[i] <- mean(bottom[j,reps,channel])
    }
  }
  results[[length(results)+1L]] <- fast
}
comparison <- dplyr::bind_rows(results)
comparison$top_error <- abs(comparison$direct_num-comparison$numerator)
comparison$bottom_error <- abs(comparison$direct_den-comparison$denominator)
stopifnot(all(comparison$top_error<=1e-10+1e-12*comparison$direct_num),
          all(comparison$bottom_error<=1e-10+1e-12*comparison$direct_den))
print(sapply(comparison[c("top_error","bottom_error")],max))
write_precise(comparison,file.path(odds_tables,"validation_products.tsv"))
cat("Saved",nrow(comparison),"independent pair checks in",odds_tables,"\n")
