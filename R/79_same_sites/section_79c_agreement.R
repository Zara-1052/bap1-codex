# 79_same_sites/section_79c_agreement.R
# If both assays show a narrower average gap, do they agree on the individual CpGs?
# Unit: a strongly oriented, commonly observed CpG in one control assignment.
# Inputs: 79a labels, 56a sample indicators, 57a deep EM and 58c evoC measurements.
# Outputs: 79_same_sites/tables/{agreement_sites,agreement}.tsv, per_site.rds
# and agreement_omitted.tsv.gz
# Working directory: research/R
# Rscript 79_same_sites/section_79c_agreement.R

suppressPackageStartupMessages(library(dplyr))
source("79_same_sites/linked_sites.R")
dyads <- same_panel()
assays <- paired_strands()
jobs <- chemical_assignments()
depths <- c(1L,3L)
tie_limit <- 1e-9       # percentage points
strong <- abs(dyads$A)>=2
direction <- sign(dyads$A)
stopifnot(all(dyads$panel_index==seq_len(nrow(dyads))-1L),all(dyads$pos0==assays$panel$pos0))

# 1. For each sex use the held adult pair in both technologies.
# Compute mutant minus control in the oriented gap at each CpG.
pair_gap <- function(i,job) {
  id <- job$test[3:4]
  evoC <- assays$value[i,id, ,"T"]
  em <- assays$em[i,id-8L, ]
  stopifnot(identical(dimnames(evoC)[[2]],dimnames(em)[[2]]),all(is.finite(evoC)),all(is.finite(em)))
  change <- function(y) {
    gap <- (y[, ,1]-y[, ,2])*direction[i]
    gap[,2]-gap[,1]
  }
  cbind(evoC=change(evoC),EM=change(em))
}
observations <- function(screen,depth) {
  i <- which(dyads$tail & assays$panel[[paste0("gain",screen)]] &
             strong & dyads$joint_depth>=depth)
  female <- pair_gap(i,jobs[[paste0(screen,"F")]])
  male <- pair_gap(i,jobs[[paste0(screen,"M")]])
  data.frame(depth,screen=as.integer(screen),panel_index=i-1L,chrom=assays$chrom[i],
      (female+male)/2,evoC_F=female[,1],EM_F=female[,2],evoC_M=male[,1],EM_M=male[,2],row.names=NULL)
}
first <- observations("11",1L)
print(head(cbind(dyads[first$panel_index+1L,c("pos0","A")],first)))
print(colMeans(first[c("evoC","EM")]))
print(cor(first$evoC,first$EM))

# 2. Zero differences have no direction. Keep ties in the frequency
# denominator, then remove them to compare signs against independence
# using the measured positive rate of each assay on the non-ties.
agreement <- function(d) {
  x <- d$evoC
  y <- d$EM
  sx <- ifelse(abs(x)<tie_limit,0,sign(x))
  sy <- ifelse(abs(y)<tie_limit,0,sign(y))
  neg <- sx<0 & sy<0
  pos <- sx>0 & sy>0
  opposed <- sx*sy<0
  tie <- sx*sy==0
  stopifnot(all(neg+pos+opposed+tie==1))
  p <- mean(sx[!tie]>0)
  q <- mean(sy[!tie]>0)
  same <- sum(neg | pos)/sum(!tie)
  chance <- p*q+(1-p)*(1-q)
  counts <- c(sites=nrow(d),both_negative=sum(neg),both_positive=sum(pos),opposed=sum(opposed),
       one_or_two_ties=sum(tie),no_tie=sum(!tie))
  rates <- c(evoC=mean(x),EM=mean(y),r=cor(x,y),sd_evoC=sqrt(mean((x-mean(x))^2)),
       sd_EM=sqrt(mean((y-mean(y))^2)),both_negative_frac=mean(neg),both_positive_frac=mean(pos),
       opposed_frac=mean(opposed),tie_frac=mean(tie),same_given_nonzero=same,
       independent_nonzero=chance,excess_nonzero=same-chance)
  list(counts=counts,rates=rates)
}
print(agreement(first))

# 3. A common error in the same tissue could make the assays seem
# more reproducible than they are across animals. Center each sex and
# technology on the sites present before computing any cross-product.
repeatability <- function(d) {
  f <- as.matrix(d[c("evoC_F","EM_F")])
  m <- as.matrix(d[c("evoC_M","EM_M")])
  f <- sweep(f,2L,colMeans(f))
  m <- sweep(m,2L,colMeans(m))
  evo <- mean(f[,1]*m[,1])
  em <- mean(f[,2]*m[,2])
  cross <- .5*(mean(f[,1]*m[,2])+mean(f[,2]*m[,1]))
  same <- .5*(mean(f[,1]*f[,2])+mean(m[,1]*m[,2]))
  difference <- mean((f[,1]-f[,2])*(m[,1]-m[,2]))
  stopifnot(abs(difference-evo-em+2*cross)<1e-9)
  c(evoC_between_sex=evo,EM_between_sex=em,cross_assay_between_sex=cross,
    cross_assay_same_sex=same,discrepancy_between_sex=difference)
}
print(repeatability(first))

# 4. Recompute every count, mean and covariance after dropping one
# chromosome. Average the four screens before calculating the interval.
records <- per_site <- omitted <- summary <- list()
for (depth in depths) {
  parts <- list()
  for (screen in age_screens) {
    key <- paste(depth,screen)
    d <- observations(screen,depth)
    per_site[[key]] <- d
    values <- do.call(rbind,lapply(0:19,function(drop) {
      use <- d[d$chrom!=drop, ]
      c(agreement(use)$rates,repeatability(use))
    }))
    records[[key]] <- data.frame(depth,screen=as.integer(screen),as.list(agreement(d)$counts),as.list(values[1, ]))
    omitted[[key]] <- data.frame(depth,screen=as.integer(screen),omit=0:19,values)
    parts[[screen]] <- values
  }
  interval <- genomic_interval(Reduce("+",parts)/4)
  summary[[as.character(depth)]] <- data.frame(depth,metric=interval$measure,
     mean=interval$value,lo=interval$lo,hi=interval$hi)
}
estimates <- bind_rows(summary)
print(filter(estimates,metric %in% c("r","evoC","EM","same_given_nonzero","independent_nonzero","excess_nonzero")))
write_precise(bind_rows(records),file.path(same_tables,"agreement_sites.tsv"))
write_precise(estimates,file.path(same_tables,"agreement.tsv"))
saveRDS(bind_rows(per_site),file.path(same_tables,"per_site.rds"))
write_precise(bind_rows(omitted),file.path(same_tables,"agreement_omitted.tsv.gz"))
cat(nrow(estimates),"agreement estimates saved in",same_tables,"\n")
