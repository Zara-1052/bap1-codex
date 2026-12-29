# 53_sequence/section_53d_strand_scores.R
# What sequence score should represent one CpG measured over both strands?
# Unit: one of 4,096 possible NNNCGNNN sequences under a specified scoring rule.
# Inputs: activity, maintenance and oxidation measurements from 53b and 53c.
# Outputs: 53_sequence/tables/{profiles.rds,oriented.tsv,scales.tsv,reference_correlations.tsv}
# Working directory: research/R
# Rscript 53_sequence/section_53d_strand_scores.R

suppressPackageStartupMessages(library(dplyr))
source("53_sequence/sequence_preferences.R")
tables <- "53_sequence/tables"
dnmt <- readRDS(file.path(tables,"methyltransferases.rds"))
tet <- readRDS(file.path(tables,"oxidation.rds"))
styles <- c("primary","max_strand","geometric","rescue","tet1","tet2",
            "titration1","titration2","forward","reverse")
enzymes <- c("A","B","TM","TH","E1","E2","D1")
features <- c(enzymes,"gc","extra_cg")

# 1. Shorter measurements are shared by every eight-base word with
# that central sequence. Preserve strand before choosing how to combine.
oriented <- dnmt$denovo %>% select(context,A,B,limit_A,limit_B,rescue_A,rescue_B) %>%
  mutate(six=substr(context,2,7),four=substr(context,3,6),reverse=reverse_word(context)) %>%
  left_join(tet$relative,by=c("six"="context"),relationship="many-to-one") %>%
  left_join(tet$ec50,by=c("four"="context"),relationship="many-to-one") %>%
  left_join(select(dnmt$maintenance,context,D1,alternative),by=c("six"="context"),relationship="many-to-one")
words <- oriented$context
opposite <- match(oriented$reverse,words)
stopifnot(identical(words,contexts(3)),!anyNA(oriented),all(opposite[opposite]==seq_along(words)))
limit <- oriented$limit_A | oriented$limit_B
risk <- limit | limit[opposite]
print(table(palindrome=words==oriented$reverse,limit_in_either=risk))
write_precise(oriented,file.path(tables,"oriented.tsv"))

# 2. Average the two orientations on the positive activity scale first.
# DNMT1 is ordinal. Only the first six biochemical predictors are logged.
# The two sequence covariates exclude the central CpG itself.
bases <- Biostrings::DNAStringSet(words)
gc <- rowSums(Biostrings::letterFrequency(bases,c("G","C")))-2
extra <- Biostrings::vcountPattern("CG",bases,fixed=TRUE)-1
example <- match("ATTCGATG",words)
print(oriented[c(example,opposite[example]),c("context",enzymes)])
print(log((oriented$A[example]+oriented$A[opposite[example]])/2))

# 3. Repeat each alternative with its own center and population SD on
# the uniform word list. These units are fixed before lab data enter.
score_both_strands <- function(style) {
  a <- as.matrix(oriented[enzymes])
  if (style=="rescue") a[,1:2] <- as.matrix(oriented[c("rescue_A","rescue_B")])
  if (style %in% c("tet1","tet2")) a[,3:4] <- as.matrix(oriented[paste0(c("TM","TH"),substr(style,4,4))])
  if (style %in% c("titration1","titration2"))
    a[,5:6] <- as.matrix(oriented[paste0(c("E1_","E2_"),substr(style,10,10))])
  if (style=="sheet_6a") a[,"D1"] <- oriented$alternative
  b <- a[opposite, ]
  combined <- switch(style,max_strand=pmax(a,b),geometric=sqrt(a*b),
                     forward=a,reverse=b,(a+b)/2)
  combined[,1:6] <- log(combined[,1:6])
  raw <- cbind(combined,gc=gc,extra_cg=extra)
  center <- colMeans(raw)
  centered <- sweep(raw,2,center)
  spread <- sqrt(colMeans(centered^2))
  stopifnot(min(spread)>0,identical(colnames(raw),features))
  list(values=sweep(centered,2,spread,"/"),
       scale=data.frame(method=style,feature=features,center,sd=spread,row.names=NULL))
}
profiles <- array(NA_real_,c(length(styles),length(words),length(features)),
                  dimnames=list(styles,words,features))
scales <- list()
for (method in styles) {
  result <- score_both_strands(method)
  profiles[method, , ] <- result$values
  scales[[method]] <- result$scale
}
stopifnot(max(abs(profiles[1:8, , ]-profiles[1:8,opposite, ]))<1e-12,
          max(abs(profiles["forward", , ]-profiles["reverse",opposite, ]))<1e-12)
correlations <- data.frame(feature=features,cor(profiles["primary", , ]),row.names=NULL)
print(correlations)
write_precise(bind_rows(scales),file.path(tables,"scales.tsv"))
write_precise(correlations,file.path(tables,"reference_correlations.tsv"))
# All on-disk word codes are zero based. Save an additional check on
# the alternative DNMT1 bucket labels outside the ten historical styles.
scores <- list(words=words,complement=opposite-1L,profiles=profiles,risk=risk,labels=features,styles=styles,
               alternative_maintenance=score_both_strands("sheet_6a")$values[,"D1"])
saveRDS(scores,file.path(tables,"profiles.rds"))
cat("Saved",length(words),"contexts and",length(styles),"historical styles in",tables,"\n")
