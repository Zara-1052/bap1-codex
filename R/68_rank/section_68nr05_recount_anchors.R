# 68_rank/section_68nr05_recount_anchors.R
# Can an independent count path recover the reference groups on chromosome 14?
# Unit: one oriented word by group and mouse, from four original 68d count arrays.
# Inputs: 68d, 53g and the 68nr01 chromosome 14 sums.
# Outputs: tables/anchor_recount.tsv and anchor_boundary.tsv.
# Working directory: research/R
# Rscript 68_rank/section_68nr05_recount_anchors.R

source("68_rank/reference_groups.R")
chr <- "chr14"
w <- word_population(chr)
d <- lapply(nano_ids,function(id) read_nano_count(chr,id)[w$sub,,,drop=FALSE])
target <- readRDS(rank_file(chr))
site_depth <- lapply(d,function(a) a[,,1]+a[,,2]+a[,,3])
observed <- Reduce("&",lapply(site_depth,function(z) z[,1]>=5 & z[,2]>=5))
enough <- as.vector(rowsum(as.integer(observed),w$region,reorder=FALSE))>=2
i <- which(observed & enough[w$region])
code <- w$code[i]
age <- do.call(cbind,w$masks[paste0(rep(c("gain","loss"),4),rep(age_screens,each=2))])[w$region[i],]
outside <- rowSums(age)==0L
comparisons <- endpoints <- list()

# 1. Reconstruct labels with the other mouse. Test the complement
# identity separately near the inclusive cutoffs. Subtraction from one
# can change the last digit and therefore a boundary classification.
for (j in 1:2) {
  counts <- d[[2*j-1]][i,,]+d[[2*j]][i,,]
  other <- d[[5-2*j]][i,,]+d[[6-2*j]][i,,]
  denominator <- other[,,"H"]+other[,,"M"]+other[,,"C"]
  h <- other[,,"H"]/denominator
  t <- (other[,,"H"]+other[,,"M"])/denominator
  complement <- 1-other[,,"C"]/denominator
  classify <- function(total) {
    quiet <- rowMeans(total)<=.2 & outside
    methyl <- rowMeans(total)>=.8 & rowMeans(h)<=.05 & outside
    rich <- rowMeans(h)>=.15 & outside & !quiet & !methyl
    gap <- h[,1]-h[,2]
    cbind(quiet,methyl,rich & gap<= -.1,rich & gap>=.1,age)
  }
  group <- classify(t)
  alternative <- classify(complement)
  endpoints[[j]] <- data.frame(mouse=mouse_ids[j],group=rank_names,
       primary=colSums(group),alternative=colSums(alternative),changes=colSums(group!=alternative))

  # 2. Read raw counts again for the measured animal. Order the four
  # responses directly from the two columns in mm10 coordinate order.
  all_calls <- apply(counts,c(1,2),sum)
  valid <- counts[,,"H"]+counts[,,"M"]+counts[,,"C"]
  responses <- cbind(n=rep(1,length(i)))
  for (base in list(all_calls,valid)) {
    hm <- counts[,,"H"]/base
    total <- (counts[,,"H"]+counts[,,"M"])/base
    responses <- cbind(responses,rowMeans(total),rowMeans(hm),hm[,1]-hm[,2],total[,1]-total[,2])
  }
  for (k in seq_len(ncol(group))) {
    rows <- group[,k]
    current <- matrix(0,4096L,9L)
    grouped <- rowsum(responses[rows,],code[rows],reorder=TRUE)
    current[as.integer(rownames(grouped))+1L,] <- grouped
    delta <- abs(current-target[j,1,k,,])
    comparisons[[length(comparisons)+1L]] <- data.frame(mouse=mouse_ids[j],group=rank_names[k],
        entries=length(delta),count_errors=sum(delta[,1]!=0),max_abs=max(delta))
  }
}
recount <- dplyr::bind_rows(comparisons)
boundary <- dplyr::bind_rows(endpoints)
print(subset(boundary,changes>0))
print(aggregate(max_abs~mouse,recount,max))
write_precise(recount,file.path(rank_tables,"anchor_recount.tsv"))
write_precise(boundary,file.path(rank_tables,"anchor_boundary.tsv"))
stopifnot(sum(recount$count_errors)==0,max(recount$max_abs)<1e-8)
cat("Saved",nrow(recount),"reference and trajectory checks in",rank_tables,"\n")
