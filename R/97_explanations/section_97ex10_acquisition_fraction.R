# 97_explanations/section_97ex10_acquisition_fraction.R
# How much of the normal 5hmCG increase remains in highly acetylated genes?
# Unit    One eligible coding gene, first averaged over all its measured
#         positions and then over each of its two local activity tails.
# Inputs  38c common DNA grid, 38f1 P20 activity and eligible labels,
#         96gd01 rankings, 97ex09 genes with a paired H2AK119ub comparison.
# Outputs 97_explanations/tables/activity_{membership.tsv.gz,positions.tsv.gz,
#         pools.tsv,means.tsv,changes.tsv,fraction.tsv,local_terms.tsv}.
# From research/R in mariner_env run   Rscript 97_explanations/section_97ex10_acquisition_fraction.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_explanations/tables"
input <- "38_gene_contacts/tables"
positions <- as.data.frame(readRDS(file.path(input,"scale_input.rds")))
grid <- as.data.frame(readRDS(file.path(input,"grid.rds")))
samples <- read.delim(file.path(input,"libraries.tsv"))
scores <- read.delim("96_gene_development/tables/genes.tsv.gz")
members <- read.delim(file.path(out,"same_gene_membership.tsv.gz"))
example <- "Kirrel3"
parts <- 5L

# 1. This question uses a third gene population. The top fifth was
# examined after the broader activity comparison. A high mean score
# need not imply that a gene contains even one H2AK119ub gain peak.
scores <- scores %>% mutate(tier=case_when(
       gene_rank<=n()%/%parts~"low",gene_rank>n()-n()%/%parts~"high",TRUE~"middle"))
stopifnot(!anyDuplicated(scores$gene_id),all(scores$upper==(scores$tier=="high")))
membership <- members %>% left_join(scores[c("gene","gene_id","tier","gene_rank","score","positions")],
           by=c("gene","gene_id"),relationship="one-to-one")
stopifnot(sum(!is.na(membership$tier))==nrow(scores))
print(with(membership,table(long_body,paired,tier,useNA="ifany")))
write_precise(membership,file.path(out,"activity_membership.tsv.gz"))

# 2. For the between-gene comparison every position in a selected
# gene contributes. For the local comparison keep floor(n/5) at each
# end of the P20 ranking, breaking ties in the original position order.
key <- c("chrom","gene","start")
ranks <- positions %>% mutate(input_row=row_number()) %>%
    dplyr::select(all_of(key),input_row,ac20) %>%
    left_join(scores[c("gene","gene_id","name","tier","positions")],by="gene",relationship="many-to-one") %>%
    group_by(gene) %>% mutate(high=rank(-ac20,ties.method="first")<=n()%/%parts,
                              low=rank(ac20,ties.method="first")<=n()%/%parts,
                              local=if_else(high,"high",if_else(low,"low","middle"))) %>% ungroup()
stopifnot(!anyNA(ranks),!any(ranks$high & ranks$low))
bins <- left_join(ranks,grid,by=key,relationship="one-to-one")
stopifnot(all(bins$n>=10L),all(table(bins$gene)>=6L))
print(head(filter(bins,name==example) %>% arrange(desc(ac20)) %>%
   dplyr::select(chrom,start,n,ac20,tier,local,H8,H12)))
write_precise(bins[c(names(ranks),"n")],file.path(out,"activity_positions.tsv.gz"))

# 3. M and H are percentages averaged over sites within each bin.
# Calculate share only after these means, and before averaging bins.
# Equal gene weight means each bin in a longer gene gets less weight.
columns <- function(mark) as.matrix(bins[paste0(mark,samples$offset)])
m <- columns("M")
h <- columns("H")
t <- columns("T")
s <- m+h
stopifnot(all(s>0),identical(samples$offset,0:15))
levels <- list(M=m,H=h,T=t,S=s,F=100*h/s)
gene_means <- function(rows,x) {
  totals <- rowsum(x[rows,,drop=FALSE],bins$gene[rows])
  totals/as.numeric(table(bins$gene[rows]))
}
sets <- list(between_high=bins$tier=="high",between_low=bins$tier=="low",
      local_high=bins$tier=="high" & bins$high,local_low=bins$tier=="high" & bins$low)
print(sapply(sets,sum))
# Check the four control and mutant pools on each side of the age comparison.
top <- gene_means(sets$between_high,h)
print(data.frame(samples[c("sample_id","stage","condition")],H=colMeans(top)))
pools <- bind_rows(lapply(names(sets),function(label) {
   take <- sets[[label]]
   means <- lapply(levels,function(x) colMeans(gene_means(take,x)))
   data.frame(label,genes=n_distinct(bins$gene[take]),positions=sum(take),samples,as.data.frame(means))
}))
write_precise(pools,file.path(out,"activity_pools.tsv"))

# 4. Divide the mutant adult-minus-P12 increase by the normal one.
# A ratio of adult levels would answer a different question. P12 and
# adult material came from distinct animals and processing series.
means <- pools %>% group_by(label,stage,condition) %>%
    summarise(genes=unique(genes),positions=unique(positions),across(c(M,H,T,S,F),mean),.groups="drop")
amount <- filter(means,label=="between_high")
acquisition <- amount %>% dplyr::select(condition,stage,H) %>%
   tidyr::pivot_wider(names_from=stage,values_from=H) %>% mutate(increase=adult-P12)
control <- filter(acquisition,condition=="control")
mutant <- filter(acquisition,condition=="mutant")
fraction <- data.frame(control=control$increase,mutant=mutant$increase,
        pct_of_control=100*mutant$increase/control$increase,
        adult_level_ratio=100*mutant$adult/control$adult)
print(acquisition)
print(fraction)
write_precise(means,file.path(out,"activity_means.tsv"))
write_precise(fraction,file.path(out,"activity_fraction.tsv"))

# 5. Across and within genes the same genotype subtraction uses
# different positions. In both cases use high minus low.
changes <- means %>% group_by(label,stage) %>%
    summarise(across(c(M,H,T,S,F),~ .x[condition=="mutant"]-.x[condition=="control"]),.groups="drop")
gaps <- changes %>% mutate(scale=sub("_.*","",label),level=sub(".*_","",label)) %>%
   group_by(scale,stage) %>%
   summarise(across(c(M,H,T,S,F),~ .x[level=="high"]-.x[level=="low"]),.groups="drop") %>%
   transmute(label=paste0(scale,"_gap"),stage,M,H,T,S,F)
changes <- bind_rows(changes,gaps)
print(as.data.frame(filter(changes,stage=="adult")))
write_precise(changes,file.path(out,"activity_changes.tsv"))

# 6. Within each adult pair and each bin, H is exactly S times F/100.
# The mean total includes untyped calls and cannot replace S here.
# Decompose before taking the mean, keeping the same genes on both sides.
c0 <- which(samples$stage=="adult" & samples$condition=="control")
c1 <- c0+4L
stopifnot(all(samples$sex[c0]==samples$sex[c1]),all(samples$batch[c0]==samples$batch[c1]))
f <- h/s
amount_term <- (s[,c1]-s[,c0])*(f[,c0]+f[,c1])/2
share_term <- (f[,c1]-f[,c0])*(s[,c0]+s[,c1])/2
stopifnot(max(abs(h[,c1]-h[,c0]-amount_term-share_term))<1e-10)
components <- bind_rows(lapply(c("local_high","local_low"),function(label) {
  take <- sets[[label]]
  data.frame(label,amount=mean(gene_means(take,amount_term)),
      composition=mean(gene_means(take,share_term)))
}))
components <- bind_rows(components,data.frame(label="local_gap",
   amount=components$amount[1]-components$amount[2],
   composition=components$composition[1]-components$composition[2])) %>%
   mutate(H=amount+composition)
print(components)
write_precise(components,file.path(out,"activity_local_terms.tsv"))
cat("Saved age and activity comparisons in",out,"\n")
