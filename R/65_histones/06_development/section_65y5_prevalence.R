# 65_histones/06_development/section_65y5_prevalence.R
# Does H2AK119ub loss in adult mutants recur where controls normally lose it?
# Unit    One eligible developmental interval in each region and reference family.
# Inputs  65y3 counts and adult opportunities, 65y4 estimates and probabilities.
# Outputs 65_histones/06_development/tables/{directions,enrichment,direct,
#         paired_correlation}.tsv and chromosome_draws.rds.
# From research/R in mariner_env run
# Rscript 65_histones/06_development/section_65y5_prevalence.R

source("65_histones/06_development/fixed_contrasts.R")
source("31_panels/overlap_measures.R")
source("shared/precision.R")
folder <- "65_histones/06_development/tables"
counts <- read.delim(file.path(folder,"counts.tsv.gz"))
paired <- read.delim(file.path(folder,"paired.tsv.gz"))
test <- read.delim(file.path(folder,"tests.tsv.gz"))
sites <- attach_opportunity(counts,paired)
weights <- draw_chromosomes(seed=5901L,draws=10000L)
saveRDS(weights,file.path(folder,"chromosome_draws.rds"))
data.table::setDTthreads(1L)

# 1. Label the four types of adult outcome, including inadequate
# support. False discovery control is separate for each of four fits.
adult_response <- function(region,method) {
  d <- sites[sites$region==region,]
  estimates <- test[test$region==region & test$method==method,]
  j <- match(d$dev_id,estimates$dev_id)
  stopifnot(!anyNA(j),!anyDuplicated(estimates$dev_id),nrow(d)==nrow(estimates))
  d <- cbind(d,estimates[j,c("eligible","coefficient","p","q")])
  hit <- d$eligible & d$q<.05
  d$gain <- hit & d$coefficient>0
  d$loss <- hit & d$coefficient<0
  d$unresolved <- d$eligible & !hit
  stopifnot(identical(!is.na(d$q),d$eligible),all((d$gain | d$loss)==hit))
  d
}
full <- adult_response("full","none")
print(with(full,table(group,eligible,loss)))
print(with(subset(full,group=="dn" & loss),table(adult_any,adult_paired)))

# 2. Keep every development label in the descriptive table. A missing
# adult estimate can never contribute to a median or a sign count.
directions <- function(d,g,mask) {
  all <- mask & d$group==g
  use <- all & d$eligible
  x <- d$coefficient[use]
  q <- unname(quantile(x,c(.25,.5,.75)))
  data.frame(group=g,n=sum(all),low=sum(all & !d$eligible),measured=sum(use),
     positive=sum(x>0),negative=sum(x<0),gain=sum(all & d$gain),loss=sum(all & d$loss),
     unresolved=sum(all & d$unresolved),mean=mean(x),median=q[2],q25=q[1],q75=q[3])
}

# 3. Average over genomic locations with assay calls fixed. Pair
# differences and odds use the very same whole-chromosome draws.
# Only the log2 odds ratio uses a half-count correction.
rates <- function(d,groups,hit,mask) {
  a <- groups$group & mask & d$eligible
  b <- groups$others & mask & d$eligible
  totals <- by_autosome(cbind(hits=a & hit,n=a,ref_hits=b & hit,ref_n=b)*1.0,d$chrom)
  z <- rbind(colSums(totals),weights%*%totals)
  stopifnot(all(z[,2]>0),all(z[,4]>0))
  odds <- log_odds(z[,1],z[,2],z[,3],z[,4])
  diff <- 100*(z[,1]/z[,2]-z[,3]/z[,4])
  limits <- function(x) unname(quantile(x[-1L],c(.025,.975)))
  a95 <- limits(odds)
  b95 <- limits(diff)
  summary <- data.frame(hits=z[1,1],n=z[1,2],ref_hits=z[1,3],ref_n=z[1,4],
      pct=100*z[1,1]/z[1,2],ref_pct=100*z[1,3]/z[1,4],log2OR=odds[1],lo=a95[1],hi=a95[2],
      diff_pp=diff[1],diff_lo=b95[1],diff_hi=b95[2])
  list(summary=summary,odds=odds)
}
developmental_loss <- group_masks(full,"dn")
print(rates(full,developmental_loss,full$loss,rep(TRUE,nrow(full)))$summary)
print(rates(full,developmental_loss,full$loss,!full$adult_any)$summary)

# 4. Repeat the comparison for each context, presence of adult
# testing, normalization, region definition and response sign.
compare <- function(d,scope,mask,region,norm) {
  counts <- do.call(rbind,lapply(c("up","dn","other"),function(g) directions(d,g,mask)))
  stopifnot(all(with(counts,low+gain+loss+unresolved==n)))
  entries <- list()
  for (contrast in c("up","dn","up_vs_dn")) {
    both <- group_masks(d,contrast)
    entries[[paste(contrast,"up")]] <- rates(d,both,d$gain,mask)
    entries[[paste(contrast,"dn")]] <- rates(d,both,d$loss,mask)
  }
  estimates <- do.call(rbind,lapply(names(entries),function(key) {
    labels <- strsplit(key," ",fixed=TRUE)[[1L]]
    data.frame(group=labels[1],response=labels[2],entries[[key]]$summary)
  }))
  joint <- entries[["up up"]]$odds-entries[["dn dn"]]$odds
  bounds <- unname(quantile(joint[-1L],c(.025,.975)))
  list(directions=data.frame(region,norm,scope,counts),
       enrichment=data.frame(region,norm,scope,estimates),
       direct=data.frame(region,norm,scope,gain_log2OR_minus_loss_log2OR=joint[1],lo=bounds[1],hi=bounds[2]))
}
results <- rho <- list()
for (region in c("full","summit")) for (norm in c("TMM","none")) {
  d <- adult_response(region,norm)
  joint <- subset(d,eligible & adult_paired)
  rank <- cor.test(joint$coefficient,joint$pair_logFC,method="spearman",exact=FALSE)
  rho[[paste(region,norm)]] <- data.frame(region,norm,n=nrow(joint),rho=unname(rank$estimate),p=rank$p.value)
  populations <- population_masks(d)
  for (scope in names(populations)) {
    results[[paste(region,norm,scope)]] <- compare(d,scope,populations[[scope]],region,norm)
  }
}
for (field in c("directions","enrichment","direct")) {
  values <- do.call(rbind,lapply(results,"[[",field))
  write_precise(values,file.path(folder,paste0(field,".tsv")))
  cat(nrow(values),field,"rows in",folder,"\n")
}
print(do.call(rbind,rho))
write_precise(do.call(rbind,rho),file.path(folder,"paired_correlation.tsv"))
