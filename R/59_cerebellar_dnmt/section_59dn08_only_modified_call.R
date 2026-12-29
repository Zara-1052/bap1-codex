# 59_cerebellar_dnmt/section_59dn08_only_modified_call.R
# Did the orientation of discordant pairs change in addition to total protection?
# Unit: one actual call per strand of a covered dyad, in one library.
# Inputs: 59dn01 word scores and calls, 59dn03 unit-pair support.
# Outputs: 59_cerebellar_dnmt/tables/allocation_counts.tsv, allocation.tsv,
# allocation_sites.rds and allocation_fits.rds.
# Working directory: research/R
# Rscript 59_cerebellar_dnmt/section_59dn08_only_modified_call.R

suppressPackageStartupMessages(library(dplyr))
source("59_cerebellar_dnmt/sparse_coefficients.R")
scores <- dnmt_scores()
support <- read.delim(file.path(dnmt_tables,"support.tsv.gz"))
groups <- c("gain","stable")
x <- cbind(offset=1,as.matrix(scores[c("A","B","TM","D1")]))
stopifnot(identical(colnames(x),dnmt_terms[1:5]))

# 1. This was a follow-up after seeing the large shift in total
# modification. With exactly one call per side, count how often
# just the forward C or just the complementary C was protected.
count_single <- function(d,j,group,screen) {
  paired <- rowSums(d$g[,j,,"n"]==1L)==2L
  i <- which(paired & dnmt_member(d$tags,group,screen))
  a <- d$g[i,j,1,"m"]
  b <- d$g[i,j,2,"m"]
  word <- d$code[i]+1L
  tab <- cbind(total=tabulate(word,4096),plus=tabulate(word[a>b],4096),minus=tabulate(word[a<b],4096))
  list(i=i,counts=tab)
}
first <- dnmt_panel("chr1")
example <- count_single(first,1,"gain","11")
print(head(data.frame(pos=first$pos[example$i],word=scores$word[first$code[example$i]+1L],
                     first$g[example$i,1,,"m"])))
print(colSums(example$counts))
by_chr <- sites <- list()
for (chr in autosomes) {
  d <- dnmt_panel(chr)
  for (j in 1:5) for (group in groups) for (screen in age_screens) {
    label <- paste(group,dnmt_names[j],screen)
    q <- count_single(d,j,group,screen)
    sites[[chr]][[label]] <- q$i
    by_chr[[label]][[chr]] <- q$counts
  }
}
saveRDS(sites,file.path(dnmt_tables,"allocation_sites.rds"))

# 2. Fit a binomial logit model conditional on observed discordance.
# A concordant dyad still contributes to discordant_pct. The slope
# estimates and condition checks use only informative words.
fit_sign <- function(table) {
  counts <- table[,c("plus","minus")]
  ok <- rowSums(counts)>0
  obs <- counts[ok,]
  design <- x[ok,]
  stopifnot(min(colSums(obs))>=8L,sum(obs)>=35L)
  model <- glm.fit(design,obs,family=binomial(),control=glm.control(epsilon=1e-10,maxit=100L))
  p <- model$fitted.values
  weight <- rowSums(obs)
  curvature <- crossprod(design,design*(weight*p*(1-p)))
  score <- crossprod(design,obs[,1]-p*weight)
  stopifnot(model$converged,max(abs(model$coefficients))<10,
            kappa(curvature,exact=TRUE)<1e5,max(abs(score))<1e-6)
  c(discordant_pct=100*sum(obs)/sum(table[,"total"]),model$coefficients/log(2))
}
rows <- coefficients <- list()
for (label in names(by_chr)) {
  cells <- by_chr[[label]]
  total <- Reduce("+",cells)
  info <- strsplit(label," ",fixed=TRUE)[[1]]
  rows[[label]] <- data.frame(group=info[1],sample=info[2],screen=as.integer(info[3]),
        dyads=sum(total[,1]),discordant=sum(total[,2:3]),plus_only=sum(total[,2]),minus_only=sum(total[,3]))
  tables <- c(list(full=total),lapply(cells,function(z) total-z))
  coefficients[[label]] <- t(vapply(tables,fit_sign,numeric(6)))
}
counts <- bind_rows(rows)
checked <- counts %>% left_join(filter(support,mode=="unit_pair") %>% select(group,sample,screen,prior=dyads),
                       by=c("group","sample","screen"),relationship="one-to-one")
stopifnot(all(checked$dyads==checked$prior))
print(filter(counts,group=="gain",sample!="WT_cerebellum"))
write_precise(counts,file.path(dnmt_tables,"allocation_counts.tsv"))

# 3. Average the two deletion and two control slopes separately.
# The pooled eight-week reference is displayed on its own.
estimates <- list()
fields <- c("discordant_pct",dnmt_terms[1:5])
for (group in groups) {
  samples <- list()
  for (name in dnmt_names) {
    series <- coefficients[paste(group,name,age_screens)]
    samples[[name]] <- simplify2array(unname(series))
  }
  samples$control <- (samples$flox1+samples$flox2)/2
  samples$deletion <- (samples$deletion1+samples$deletion2)/2
  samples$difference <- samples$deletion-samples$control
  estimates[[group]] <- samples
}
estimates$gain_minus_stable <- Map("-",estimates$gain,estimates$stable)
report <- list()
for (group in names(estimates)) for (sample in names(estimates[[group]])) {
  values <- estimates[[group]][[sample]]
  stopifnot(identical(dimnames(values)[[2]],fields))
  for (metric in fields) {
    result <- dnmt_summary(values[,metric,])
    report[[length(report)+1L]] <- data.frame(group,sample,metric,result)
  }
}
all_results <- bind_rows(report)
print(filter(all_results,sample=="difference",metric %in% c("discordant_pct","A")))
saveRDS(estimates,file.path(dnmt_tables,"allocation_fits.rds"))
write_precise(all_results,file.path(dnmt_tables,"allocation.tsv"))
cat(nrow(all_results),"conditional summaries in",dnmt_tables,"\n")
