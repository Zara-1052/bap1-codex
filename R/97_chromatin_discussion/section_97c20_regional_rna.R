# 97_chromatin_discussion/section_97c20_regional_rna.R
# Does lower local H3K27me3 accumulation coincide with less loss of nuclear RNA?
# Unit    One 4,001 bp summit window and its containing 25 kb bin, with four pairs per outcome.
# Inputs  29k13 and 29k18 weights, 29h03 adult local tracks, 34b RNA log CPM and 97c12 summit positions.
# Outputs 97_chromatin_discussion/tables/response_* with exact bins and all outcome contrasts.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c20_regional_rna.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)

base <- "29_k36/tables"
positions <- read.delim(file.path(out,"peak_evidence.tsv.gz"))
rna <- read.delim("34_regional/tables/rna_bin_logcpm.tsv.gz")
me3 <- readRDS("29_timing/tables/signals/plot.rds")$signal$adult$local
first_weights <- as.data.frame(readRDS(file.path(base,"splits/k36_all_weights.rds")))
updated_weights <- as.data.frame(readRDS(file.path(base,"six/six_weights.rds")))
plans <- read.delim(file.path(base,"splits/k36_all_splits.tsv"))
control_numbers <- c(1L,2L,4L)
test_numbers <- c(3L,5L,6L,7L)
width <- 25000L

# 1. 29k13 selected the high and low quartiles in two of the
# five H3K36me2 pairs (fourth pair omitted). The expression
# adjustment includes baseline RNA in three controls. It differs
# from the six-pair K36 match designed for the age comparison.
selection <- plans %>% filter(mode=="expression",mark=="k36me2")
stopifnot(all(selection$success),!length(intersect(control_numbers,test_numbers)))
print(count(selection,n,n_upper,n_lower))
print(head(selection[,c("run","select","baseline","validate","ess_high","ess_low")]))

# 2. The RNA response uses the fixed genomic bin containing the
# summit. Several summits may fall in one bin. Each contributes
# according to its own site weight in this analysis.
rna_names <- paste0("RNAseqLate",rep(c("Ctrl","Mut"),each=4),test_numbers)
histone_names <- paste0("adult_me3_",rep(c("ctrl","mut"),each=4),"_all_",1:4)
wanted <- positions %>% transmute(landmark,chrom,center,start=(center%/%width)*width,end=start+width)
key <- c("chrom","start","end")
unmatched <- anti_join(wanted,rna,by=key)
if (nrow(unmatched)) {print(unmatched[1,]);stop("RNA bin absent")}
signals <- left_join(wanted,select(rna,all_of(c(key,rna_names))),by=key,relationship="many-to-one")
samples <- as.matrix(signals[,rna_names])
local <- me3[signals$landmark,histone_names]
stopifnot(!anyNA(samples),!anyNA(local),!anyDuplicated(signals$landmark))
print(signals[1:2,c("landmark","chrom","center","start","end",rna_names[1])])
cat(nrow(signals),"summits in",nrow(unique(signals[key])),"RNA bins\n")
write_precise(signals,file.path(out,"response_bins.tsv.gz"))

# 3. For the first comparison, high and low are weighted means of
# unlogged H3K27me3 heights. Divide them before taking logs. RNA is
# already log2 CPM, so subtract the group means on that scale.
arms <- bind_rows(
  first_weights %>% filter(mode=="expression") %>%
    transmute(version="expression",mark,landmark,high=w_high,low=w_low),
  updated_weights %>% filter(scope=="all",contrast %in% c("k36me2_balanced","k36me3_balanced")) %>%
    transmute(version="six_balanced",mark=sub("_balanced","",contrast),landmark,high,low))
measure <- function(weights) {
  order <- match(signals$landmark,weights$landmark)
  stopifnot(!anyNA(order),!anyDuplicated(weights$landmark),length(order)==nrow(weights))
  w <- as.matrix(weights[order,c("high","low")])
  stopifnot(all(abs(colSums(w)-1)<1e-10))
  h <- crossprod(w,local)
  r <- crossprod(w,samples)
  paired <- data.frame(condition=rep(c("ctrl","mut"),each=4))
  bind_rows(
    data.frame(paired,endpoint="H3K27me3",track=colnames(h),pair=1:4,
        upper=h[1,],lower=h[2,],log2contrast=log2(h[1,]/h[2,])),
    data.frame(paired,endpoint="nuclear_RNA",track=colnames(r),pair=test_numbers,
        upper=r[1,],lower=r[2,],log2contrast=r[1,]-r[2,]))
}
values <- arms %>% group_by(version,mark) %>% group_modify(~measure(.x)) %>% ungroup()
print(filter(values,version=="expression",mark=="k36me2") %>% select(endpoint,track,log2contrast))
write_precise(values,file.path(out,"response_libraries.tsv"))

# 4. The RNA animals held out of adjustment have replicate numbers
# 3, 5, 6 and 7. Pair within an assay. Cross-assay matching between
# an RNA animal and an H3K27me3 animal is unnecessary.
pairs <- values %>% select(version,mark,endpoint,condition,pair,log2contrast) %>%
    tidyr::pivot_wider(names_from=condition,values_from=log2contrast) %>%
    mutate(effect=mut-ctrl)
stopifnot(!anyNA(pairs))
estimates <- pairs %>% group_by(version,mark,endpoint) %>%
  summarise(pairs=n(),estimate=mean(effect),half=qt(.975,pairs-1)*sd(effect)/sqrt(pairs),
    lower=estimate-half,upper=estimate+half,.groups="drop") %>% select(-half)
print(estimates)
write_precise(pairs,file.path(out,"response_pairs.tsv"))
write_precise(estimates,file.path(out,"response_estimates.tsv"))
cat("Saved expression-matched and six-pair estimates in",out,"\n")

