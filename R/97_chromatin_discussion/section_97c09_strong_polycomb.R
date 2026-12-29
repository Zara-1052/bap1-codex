# 97_chromatin_discussion/section_97c09_strong_polycomb.R
# Do the strongest Polycomb windows lose H2AK119ub relative to less extreme windows?
# Unit    A common 25 kb window, then one library measured in both window groups.
# Inputs  39g2 common grid and 39k1 mark signals, 03_regions/tables/adult_pc1.tsv.gz.
# Outputs 97_chromatin_discussion/tables/strong_{support,libraries,dates,changes}.tsv.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c09_strong_polycomb.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)

folder <- "39_contact_reviews/tables"
grid <- as.data.frame(readRDS(file.path(folder,"grid.rds")))
histone <- readRDS(file.path(folder,"review_mark_signals.rds"))
pc1 <- read.delim("03_regions/tables/adult_pc1.tsv.gz")
eligible <- subset(grid,valid)
stopifnot(identical(histone$grid_rows,which(grid$valid)),
          all(eligible$end-eligible$start==25000L),!anyDuplicated(eligible[c("chrom","start")]))

# 1. The strongest windows have the smallest average rank across
# four control H3K27me3 tracks. A contact between any specific pair
# of windows need never have been observed. 39g1 required the common
# Hi-C mask before ranking the retained autosomal windows.
label <- function(percent) {
  case_when(percent<=0.5 ~ "strong",percent>2.5 & percent<=12 ~ "comparison",TRUE ~ "elsewhere")
}
eligible$adult <- label(eligible$adult_me3_percent)
eligible$P12 <- label(eligible$P12_me3_percent)
stopifnot(all((eligible$adult=="strong")==eligible$hub),
          all((eligible$adult=="comparison")==eligible$ordinary),
          all((eligible$P12=="strong")==eligible$early_hub))
support <- count(eligible,adult,P12,name="windows")
print(xtabs(windows~adult+P12,support))
print(head(arrange(eligible,adult_me3_percent)[c("chrom","start","end","adult","P12")]))
write_precise(support,file.path(out,"strong_support.tsv"))

# 2. Contrast two mean signals within the same H2AK119ub library.
# A factor multiplying both cancels. A spatially varying recovery
# difference could still bias this comparison.
tracks <- as.data.frame(histone$samples)
first <- tracks$track[tracks$mark=="ub" & tracks$stage=="P12"][1]
y <- histone$signals[,first]
strong <- eligible$adult=="strong"
comparison <- eligible$adult=="comparison"
cat(first,"log2 strong/comparison",log2(mean(y[strong])/mean(y[comparison])),"\n")

# Use opposite-age control labels when H3K27me3 is the response.
# This keeps the adult observations out of the ranking itself.
enrichment <- function(row) {
  z <- tracks[row,]
  signal <- histone$signals[,z$track]
  ref <- if (z$mark=="ub") "adult" else "P12"
  high <- eligible[[ref]]=="strong"
  other <- eligible[[ref]]=="comparison"
  a <- mean(signal[high])
  b <- mean(signal[other])
  stopifnot(is.finite(a),a>0,is.finite(b),b>0)
  data.frame(stage=z$stage,reference=ref,assay=z$mark,track=z$track,condition=z$condition,
       batch=as.character(z$collection),n_top=sum(high),n_other=sum(other),top=a,other=b,
       value=log2(a/b),scaled=log2((a/mean(signal))/(b/mean(signal))))
}
selected <- which(tracks$mark=="ub" | (tracks$mark=="me3" & tracks$stage=="adult"))
ratios <- bind_rows(lapply(selected,enrichment))
print(ratios[ratios$assay=="ub",c("track","value","scaled")])

# 3. Signed PC1 can cross zero. Subtract the two means.
# Keep complete support across all
# six adult libraries before computing either group's mean.
fields <- paste0(rep(c("ctrl","mut"),each=3),"_M",1:3)
unmatched <- anti_join(eligible,pc1,by=c("chrom","start"))
observed <- eligible %>% select(chrom,start,adult) %>%
  left_join(select(pc1,chrom,start,all_of(fields)),by=c("chrom","start"),relationship="one-to-one")
available <- complete.cases(observed[fields])
cat(nrow(unmatched),"unmatched windows and",sum(!available),"without complete PC1\n")
top_pc <- colMeans(observed[available & observed$adult=="strong",fields])
other_pc <- colMeans(observed[available & observed$adult=="comparison",fields])
signed <- data.frame(stage="adult",reference="adult",assay="pc1",track=paste0("adult_",fields),
   condition=sub("_.*","",fields),batch="one",n_top=sum(available & observed$adult=="strong"),
   n_other=sum(available & observed$adult=="comparison"),top=top_pc,other=other_pc,
   value=top_pc-other_pc,row.names=NULL)
all_libraries <- bind_rows(ratios,signed)
write_precise(all_libraries,file.path(out,"strong_libraries.tsv"))

# 4. The per-date signs answer whether the average hides a reversal.
# The fitted effect uses library weights with date fixed. A date with
# two mice in each group has twice the weight of a date with one.
dates <- ratios %>% filter(assay=="ub") %>% group_by(stage,batch) %>%
  summarise(ctrl=mean(value[condition=="ctrl"]),mut=mean(value[condition=="mut"]),
            contrast=mut-ctrl,.groups="drop")
print(dates)
write_precise(dates,file.path(out,"strong_dates.tsv"))
change <- function(x,quantity="value") {
  x$response <- x[[quantity]]
  x$mutant <- as.integer(x$condition=="mut")
  x$batch <- factor(x$batch)
  balance <- table(x$batch,x$condition)
  stopifnot(all(balance[,"ctrl"]==balance[,"mut"]))
  fit <- if(nlevels(x$batch)==1) lm(response~mutant,x) else lm(response~mutant+batch,x)
  effect <- unname(coef(fit)["mutant"])
  bounds <- confint(fit,"mutant",level=.95)
  data.frame(assay=x$assay[1],stage=x$stage[1],reference=x$reference[1],quantity=quantity,
    n_top=x$n_top[1],n_other=x$n_other[1],n_ctrl=sum(!x$mutant),n_mut=sum(x$mutant),
    n_dates=nlevels(x$batch),delta=effect,lo=bounds[1],hi=bounds[2],
    pct=if(x$assay[1]=="pc1") NA_real_ else 100*(2^effect-1))
}
changes <- bind_rows(
  change(subset(ratios,assay=="ub" & stage=="P12")),
  change(subset(ratios,assay=="ub" & stage=="adult")),
  change(subset(ratios,assay=="me3")),
  change(signed,"top"),change(signed,"other"),change(signed,"value"))
print(changes)
write_precise(changes,file.path(out,"strong_changes.tsv"))
cat("Saved within-library mark ratios, PC1 differences and date contrasts in",out,"\n")
