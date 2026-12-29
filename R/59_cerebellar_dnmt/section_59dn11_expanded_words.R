# 59_cerebellar_dnmt/section_59dn11_expanded_words.R
# Can an independent fit using both orientations recover the matched A slope?
# Unit: an observed strand at a normal gain CpG, matched by the complete written word.
# Inputs: 59dn01 Gabel counts and independent He dyads, 59dn07 matched estimates.
# Outputs: 59_cerebellar_dnmt/tables/motif_check.tsv and expanded_word_counts.tsv.gz.
# Working directory: research/R
# Rscript 59_cerebellar_dnmt/section_59dn11_expanded_words.R

suppressPackageStartupMessages(library(dplyr))
source("59_cerebellar_dnmt/cerebellar_profiles.R")
scores <- dnmt_scores()
balanced <- read.delim(file.path(dnmt_tables,"balanced_effects.tsv.gz"))
target <- filter(balanced,method=="motif",match=="gain",group=="gain",metric %in% c("T","A"),
                 sample %in% dnmt_names[1:4])

# 1. Expand the site table directly, preserving two records when a
# mouse has both sides. Assign the observed strand's written word and
# the external reference level at the same position.
expand_strands <- function(chr) {
  data <- dnmt_panel(chr)
  gain <- bitwAnd(data$tags,2L)>0L
  dim(gain) <- dim(data$tags)
  colnames(gain) <- age_screens
  known <- rowSums(data$he[,,,"n"]==0L)==0L
  select <- which(known & rowSums(gain)>0L)
  counts <- data$g[select,1:4,,]
  idx <- which(counts[,,,"n"]>0L,arr.ind=TRUE)
  i <- select[idx[,1]]
  side <- idx[,3]
  code <- data$code[i]
  word <- ifelse(side==1,code,scores$comp[code+1L])
  response <- 100*counts[,,,"m"][idx]/counts[,,,"n"][idx]
  h <- data$he[i,,,]
  baseline <- 100*rowMeans(h[,,,"m"]/h[,,,"n"])
  data.frame(chrom=chr,pos=data$pos[i],code=word,j=idx[,2],side,T=response,centered=response-baseline,
             gain[i,,drop=FALSE],check.names=FALSE,row.names=NULL)
}
observed <- bind_rows(lapply(autosomes,expand_strands))
print(head(observed))

# 2. Here all 4,096 written contexts are candidates. A word and
# its reverse complement must have equal mass. Words identical to
# their reverse complements have no directional contrast.
design <- cbind(1,as.matrix(scores[c("A","B","TM","D1")]))
results <- numbers <- list()
for (screen in age_screens) {
  selected <- observed[observed[[screen]],]
  key <- selected$code+1L+(selected$j-1L)*4096L
  coverage <- matrix(tabulate(key,4096L*4L),4096L,4L,dimnames=list(NULL,dnmt_names[1:4]))
  fewest <- apply(coverage,1,min)
  opposite <- scores$comp+1L
  weight <- pmin(fewest,fewest[opposite])
  weight[scores$code==scores$comp] <- 0
  keep <- weight>0
  stopifnot(all(weight==weight[opposite]))
  numbers[[screen]] <- data.frame(screen,word=scores$word,coverage,weight)
  group_sums <- rowsum(as.matrix(selected[c("T","centered")]),key,reorder=FALSE)
  where <- as.integer(rownames(group_sums))
  # Fitting both orientations admits an intercept. Twice the centered
  # rate recovers the paired difference under these symmetric weights.
  for (j in 1:4) {
    index <- match(which(keep)+(j-1L)*4096L,where)
    means <- group_sums[index,,drop=FALSE]/coverage[keep,j]
    fit <- lm.wfit(design[keep,],2*means[,"centered"],w=weight[keep])
    stopifnot(!anyNA(index),fit$rank==5L)
    results[[length(results)+1L]] <- data.frame(sample=dnmt_names[j],screen,
        A=unname(fit$coefficients[2]),T=weighted.mean(means[,"T"],weight[keep]),mass=sum(weight))
  }
}
estimate <- bind_rows(results)
print(estimate)
for (i in seq_len(nrow(target))) {
  v <- estimate[[target$metric[i]]][estimate$sample==target$sample[i]]
  stopifnot(length(v)==4L,abs(mean(v)-target$value[i])<1e-7)
}
write_precise(estimate,file.path(dnmt_tables,"motif_check.tsv"))
write_precise(bind_rows(numbers),file.path(dnmt_tables,"expanded_word_counts.tsv.gz"))
cat("Expanded orientation estimates in",dnmt_tables,"\n")
