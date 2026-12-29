# Rscript verification/external/check_56j2.R
source("56_direction/matched_strands.R")
source("verification/external/direction_checks.R")

# 1. The original sparse-cell test assigns arms independently of the
# predictors. Use its PCG64 procedure, then recover averages by direct
# site weighting. Include ties at known locations every 27th record.
rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(6521L)
n <- 9300L
chrom <- array_from_file(rng$integers(1L,20L,n))
word <- array_from_file(rng$integers(0L,89L,n))
loss <- array_from_file(rng$binomial(1L,.25,n))==1
bin <- array_from_file(rng$integers(0L,8L,n))
key <- word+4096L*bin
x <- array_from_file(rng$normal(size=reticulate::tuple(n,length(strand_values))))
colnames(x) <- strand_values
i <- seq(1,n,by=27)
x[i,1] <- x[i,2]
x[,3] <- x[,1]-x[,2]
x[,9:11] <- cbind(x[,3]>0,x[,3]<0,x[,3]==0)
x[,12:14] <- matrix(0:266,ncol=3L,byrow=TRUE)[word+1L,]
for (match_cells in c(FALSE,TRUE)) {
  cells <- summarize_matched_cells(x,chrom,key,loss,match_cells)
  for (drop in c(0L,3L,14L)) {
    j <- which(chrom!=drop)
    group <- interaction(word[j],bin[j],drop=TRUE)
    size <- table(group,loss[j])
    total <- apply(size,1,min)
    weights <- if (match_cells) total[group]/size[cbind(as.integer(group),1L+loss[j])] else rep(1,length(j))
    for (arm in c("gain","loss")) {
      ok <- loss[j]==(arm=="loss")
      means <- apply(x[j[ok],],2,weighted.mean,w=weights[ok])
      current <- cells[cells$arm==arm & cells$omit==drop,]
      stopifnot(nrow(current)==1L,abs(current$mass-sum(weights[ok]))<1e-9,
          current$in_matched==sum(weights[ok]>0),max(abs(means-unlist(current[strand_values])))<1e-9)
    }
  }
}
cat("The paired match agrees with site-weighted means, support and mass in all 12 comparisons\n")

# 2. Compare the nanopore-only calculation at the same measurements.
# The older table retains 10 digits. Repeat the 11-digit serialization
# of the direction result separately to check the printed discrepancy.
study <- "../investigations/nanopore/results/orientation_balance.tsv.gz"
independent <- read_tsv(study)
new <- read_tsv(file.path(direction_tables,"strand_nano.tsv.gz"))
current <- subset(new,metric=="gap" & class_name!="shift")
old <- subset(independent,panel=="all")
target <- paste(current$animal,ifelse(current$procedure=="raw","unmatched",current$procedure),
                current$arm,paste0(current$class_name,"_T"))
ids <- paste(old$sample,old$method,old$arm,old$metric)
stopifnot(!anyDuplicated(ids),!anyDuplicated(target))
j <- match(target,ids)
stopifnot(length(j)==120L,!anyNA(j))
a <- as.matrix(current[c("value","lo","hi","screen_low","screen_high")])
b <- as.matrix(old[j,c("value","lo","hi","split_min","split_max")])
stopifnot(all(abs(a-b)<=5e-8+1e-8*abs(b)))
printed <- matrix(as.numeric(sprintf("%.11g",a)),nrow(a))
record <- data.frame(animal=current$animal,method=current$procedure,arm=current$arm,
       feature=current$class_name,new=printed[,1],prior=b[,1],maximum_error=apply(abs(printed-b),1,max))
full <- transform(record,new=a[,1],maximum_error=apply(abs(a-b),1,max))
write_precise(full,"verification/external/56j2_nanopore.tsv")
# The last exported digit is uncertain if a rounded sum is exactly
# on a decimal boundary. Allow 1e-9 for this historical formatting only.
test <- compare_tables(record,file.path(original_direction,"check_nanopore.tsv"),"nanopore cross-check",
          c("animal","method","arm","feature"),c("new","prior","maximum_error"),1e-9)
save_comparison(test,"verification/external/56j2.tsv")
