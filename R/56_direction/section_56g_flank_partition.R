# 56_direction/section_56g_flank_partition.R
# How much of DNMT3A strand preference is captured by individual flanking bases?
# Unit: one of 4,096 oriented 8-mers, each counted once.
# Inputs: 53d biochemical profiles, reverse complements and standardized scores.
# Outputs: 56_direction/tables/flank_models.rds and base_coefficients.tsv, flank_terms.tsv.gz.
# Working directory: research/R
# Rscript 56_direction/section_56g_flank_partition.R

source("56_direction/selected_sites.R")
folder <- "56_direction/tables"
scores <- read_preferences()
words <- scores$words
reverse <- scores$complement+1L
nuisance <- c("intercept","B","TM","D1")
original <- cbind(intercept=1,orientation_scores(0:4095,scores)[,c("A","B","TM","D1")])
stopifnot(length(words)==4096L,all(reverse[reverse]==seq_along(words)))

# 1. Compare the base at each of three positions with that in its
# reverse-complement word. A fourth base indicator is redundant. The
# mirrored right flank is already present through this subtraction.
indicators <- lapply(1:3,function(i) {
  base <- substring(words,i,i)
  z <- outer(base,c("A","C","G"),"==")*1
  colnames(z) <- paste0("left",4-i,"_",c("A","C","G"))
  z
})
left <- do.call(cbind,indicators)
change <- left-left[reverse,]
print(head(data.frame(word=words,other=words[reverse],change)))
stopifnot(all(change[words==words[reverse],]==0))

# 2. Fit the nine contrasts jointly with the three other biochemical
# scores. All possible words have equal weight here, irrespective of
# frequency in the cerebellar measurements. Preserve the original scale.
x <- cbind(original[,nuisance],change)
fit <- lm.fit(x,original[,"A"])
stopifnot(fit$rank==ncol(x))
beta <- fit$coefficients
additive <- as.vector(change%*%beta[colnames(change)])
other <- as.vector(original[,nuisance]%*%beta[nuisance])
residual <- original[,"A"]-other-additive
stopifnot(max(abs(crossprod(x,residual)))<1e-9)
coefficients <- data.frame(term=names(beta),estimate=as.numeric(beta))
terms <- data.frame(code=0:4095,word=words,opposite=words[reverse],A=original[,"A"],
                    other,additive,residual)
print(coefficients)
print(terms[which.max(abs(terms$residual)),])

# 3. The partition estimates two slopes. The third design instead
# estimates the original preference conditional on all nine indicators.
# Both are used on the same measured sites in 57l and in the pilot.
models <- list(original=original,
               partition=cbind(original[,nuisance],additive,residual),
               bases=cbind(original,change))
for (name in names(models)) {
  z <- models[[name]]
  stopifnot(qr(z)$rank==ncol(z),max(abs(z[reverse,-1]+z[,-1]))<1e-10)
  cat(name,ncol(z),"independent columns\n")
}
write_precise(coefficients,file.path(folder,"base_coefficients.tsv"))
write_precise(terms,file.path(folder,"flank_terms.tsv.gz"))
saveRDS(models,file.path(folder,"flank_models.rds"))
cat(nrow(terms),"words saved in",folder,"\n")
