# 29_position/section_29ps06d_direction_impact.R
# Do any genes change their three-collection classification after handling exact ties?
# Unit    a gene-level direction under the earlier calculation and the count-defined correction
# Inputs  29ps06b–c historical and corrected gene changes, 29ps05 chromosome draws
# Outputs 29_position/tables/ side-by-side direction frequencies, membership changes and corrected intervals
# From research/R in mariner_env run
# Rscript 29_position/section_29ps06d_direction_impact.R

library(data.table)
setDTthreads(1L)
source("29_position/pair_effects.R")
out <- position_root
draws <- readRDS(file.path(out,"chromosome_draws.rds"))
original <- fread(file.path(out,"historical_gene_directions.tsv.gz"),dec=".")
corrected <- fread(file.path(out,"corrected_gene_directions.tsv.gz"),dec=".")
stopifnot(identical(original$id,corrected$id),identical(original$chrom,corrected$chrom),
          max(abs(original$weight-corrected$weight))<1e-10)

# 29ps06d.1  Apply the same strict inequalities to both versions ----
# The first three tests use the overall change. The last
# two require the same sign on every collection date.
classify <- function(d) {
  tests <- list()
  for (label in c("early","adult","me1","ac")) {
    y <- as.matrix(d[,startsWith(names(d),paste0(label,"_")),with=FALSE])
    overall <- d[[label]]
    tests[[label]] <- list(higher=overall>0,lower=overall<0,same=overall==0,
               higher_all=rowSums(y>0)==ncol(y),lower_all=rowSums(y<0)==ncol(y))
  }
  choices <- c("lower","higher")
  for (a in choices) for (m in choices) for (z in choices) {
    label <- paste(a,m,z,sep="_")
    tests$adult_me1_ac[[label]] <- tests$adult[[a]] & tests$me1[[m]] & tests$ac[[z]]
  }
  tests
}
old <- classify(original)
current <- classify(corrected)
print(table(before=old$adult$higher_all,after=current$adult$higher_all))
print(corrected[old$adult$higher_all!=current$adult$higher_all,
       .(name,id,adult,`adult_2024-01-03`,`adult_2024-07-25`,`adult_2025-04-01`)])

# 29ps06d.2  Quantify shifts with weights and resamples held fixed ----
# Hold the source solver masses fixed here to isolate only
# the effect of the sign decision. Recompute chromosome limits
# from the indicator in each version.
mass <- original$weight
chrom <- original$chrom
denominator <- chromosome_totals(mass,chrom,draws)
frequencies <- changes <- assignments <- list()
for (mark in names(old)) for (label in names(old[[mark]])) {
  a <- old[[mark]][[label]]
  b <- current[[mark]][[label]]
  terms <- cbind(earlier=a,corrected=b,change=as.integer(b)-as.integer(a))
  boot <- chromosome_totals(terms*mass,chrom,draws)/as.vector(denominator)
  ci <- apply(boot,2L,probability_limits)
  tag <- data.table(marker=mark,direction=label)
  frequencies[[length(frequencies)+1L]] <- cbind(tag,version=colnames(terms),count=colSums(terms),
      n=nrow(terms),proportion=colMeans(terms),weighted=colSums(mass*terms),chr_low=ci[1L,],chr_high=ci[2L,])
  assignments[[length(assignments)+1L]] <- cbind(tag,original[,.(id,name)],before=a,after=b)
  changed <- which(a!=b)
  if (length(changed))
    changes[[length(changes)+1L]] <- cbind(tag,original[changed,.(id,name,weight)],before=a[changed],after=b[changed])
}
tab <- rbindlist(frequencies)
change <- rbindlist(changes)
print(change)
print(tab[marker=="adult" & direction=="higher_all"])
for (d in list(old,current)) {
  higher <- sum(d$adult$higher_all)
  lower <- sum(d$adult$lower_all)
  cat(higher,"always higher,",lower,"always lower,",nrow(original)-higher-lower,"other or tied\n")
}
write_precise(tab,file.path(out,"frequency_changes.tsv"))
write_precise(tab[version=="corrected",!"version"],file.path(out,"corrected_direction_frequencies.tsv"))
write_precise(rbindlist(assignments),file.path(out,"direction_decisions.tsv.gz"))
write_precise(change,file.path(out,"changed_membership.tsv"))
cat("Saved",nrow(change),"changed gene memberships in",out,"\n")
