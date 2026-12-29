# 29_residue/section_29re09_gene_assignments.R
# How much of the RNA association remains after balancing the surrounding chromatin?
# Unit    one expressed gene weighted against other eligible genes or the opposite pattern
# Inputs  29re08 gene-level measurements and three-mark labels
# Outputs 29_residue/tables/ gene assignment diagnostics, paired masses and weighted RNA event rates
# From research/R in mariner_env run
# Rscript 29_residue/section_29re09_gene_assignments.R

library(data.table)
setDTthreads(1L)
source("29_residue/gene_arms.R")
out <- residue_root
terms <- c(basic_gene,history_marks)
summarize <- c(terms,"all_me1","all_tri","all_k","length","logFC")
flags <- unlist(lapply(gene_fields,function(term)paste(term,c("down","up","negative","untested"),sep="_")))

# 29re09.1  Inspect the 44 confirmed genes before applying any matching ----
# This comparison arose after the RNA pattern had been seen.
# The 716 other genes include seven confirmed in the opposite
# direction. Use all 24 libraries for the original FDR calls.
d <- selected_gene("initial")
exposed <- d$confirmed=="higher"
print(table(higher=exposed,lower_RNA=d$adult_genotype_down))
print(d[exposed & !adult_genotype_negative,.(gene,id10,adult_genotype_change,adult_genotype_q)])
fit <- overlap_weights(exposed,as.matrix(d[,..terms]))
print(fit$balance)

# 29re09.2  Compare eligibility, covariate balance and concentration ----
# The full-library definition also supports the direct comparison
# with the opposite arm. Match the measured declines only for
# that contrast. A small or overly concentrated arm fails.
weighted_genes <- function(d,key) {
  groups <- gene_membership(d,key$selection,key$reference)
  high <- groups$high
  low <- groups$low
  take <- high | low
  status <- cbind(key,n=nrow(d),high=sum(high),low=sum(low),
           n_chr_high=uniqueN(d$chrom[high]),n_chr_low=uniqueN(d$chrom[low]))
  active <- if (key$method=="direct") character() else terms
  if (key$method=="declines") active <- c(terms,"all_me1","all_tri")
  design <- if (length(active)) as.matrix(d[take,..active]) else matrix(0,sum(take),0L)
  fit <- tryCatch(overlap_weights(high[take],design),BalanceFailure=function(e)e)
  if (inherits(fit,"BalanceFailure"))
    return(list(status=cbind(status,supported=FALSE,reason=conditionMessage(fit))))
  w <- matrix(0,nrow(d),2L)
  w[take,] <- cbind(fit$high,fit$low)
  ess <- 1/colSums(w^2)
  status[,c("high_ess","low_ess","max_weight","smd"):=
       list(ess[1],ess[2],max(w),max(c(0,abs(fit$balance$weighted_smd))))]
  if (min(ess)<15 || max(w)>.15 || min(status$n_chr_high,status$n_chr_low)<6L) {
    reason <- "Support below 15 effective genes or 6 chromosomes, or maximum weight over 0.15"
    return(list(status=cbind(status,supported=FALSE,reason=reason)))
  }
  if (length(active)) stopifnot(max(abs(crossprod(w[take,1L]-w[take,2L],design)))<1e-6)
  for (field in summarize) if (all(is.finite(d[[field]]))) {
     values <- as.vector(crossprod(w,d[[field]]))
     status[,(paste0(field,c("_higher","_control"))):=as.list(values)]
  }
  list(status=cbind(status,supported=TRUE,reason=NA_character_),w=w)
}

# 29re09.3  Apply each assignment to the original RNA events ----
# Repeat on all 760 genes and on the 701 with complete location
# measurements. The two versions of the site-level chromatin
# analysis preserve the same RNA eligibility.
plans <- data.table(selection=c(rep("confirmed",2),rep("majority",2),rep("profile_all",5)),
                   reference=c(rep("others",6),rep("lower",3)),
                   method=c(rep(c("direct","matched"),4),"declines"))
for (phase in periods) {
  data <- selected_gene(phase)
  fits <- weights <- rates <- list()
  for (population in c("all","located")) {
    q <- if (population=="all") data else data[at_701==TRUE]
    draws <- chromosome_draws(q$chrom)
    for (i in seq_len(nrow(plans))) {
      stamp <- cbind(population=population,plans[i])
      model <- weighted_genes(q,stamp)
      fits[[length(fits)+1L]] <- model$status
      if (!model$status$supported) next
      w <- model$w
      weights[[length(weights)+1L]] <- cbind(stamp,q[,.(landmark,id=id10)],higher=w[,1],comparison=w[,2])
      for (endpoint in flags) {
        result <- weighted_event(q,w,q[[endpoint]],cbind(stamp,event=endpoint),draws)
        rates[[length(rates)+1L]] <- result$results
      }
    }
  }
  prefix <- file.path(out,paste0("residue_genes_",phase,"_"))
  effects <- rbindlist(rates)
  print(effects[population=="all" & selection=="confirmed" & event=="adult_genotype_down",
       .(method,high_events,low_events,high_fraction,low_fraction,ratio,ratio_low,ratio_high)])
  write_precise(rbindlist(fits,fill=TRUE),paste0(prefix,"assignment.tsv"))
  write_precise(rbindlist(weights),paste0(prefix,"weights.tsv.gz"))
  write_precise(effects,paste0(prefix,"events.tsv"))
  cat(phase,nrow(effects),"RNA event comparisons in",out,"\n")
}
