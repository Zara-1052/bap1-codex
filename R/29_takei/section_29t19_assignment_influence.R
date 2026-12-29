# 29_takei/section_29t19_assignment_influence.R
# Could one site explain why the two image assignments give different outcomes?
# Unit    A comparison on the same 2,476 summits with one normal assignment varied.
# Inputs  29t14a counts and representative sites, both versions of 29t18a and 29t18b.
# Outputs 29_takei/tables/transfer/ takei_paircheck_effects.tsv,
#         takei_paircheck_samples.tsv.gz and takei_paircheck_influence.tsv.
# From research/R in mariner_env run
# Rscript 29_takei/section_29t19_assignment_influence.R

library(data.table)
setDTthreads(1L)
source("29_takei/conditional_profiles.R")
out <- transfer
d <- image_sites("median","single")
y <- site_counts(d)
boot <- resample_sides(d$chrom)
stopifnot(!anyDuplicated(d$bin_id))

# 29t19.1  Align both assignments to the same full cohort ----
# An unselected summit receives zero in that assignment. Sum the
# smaller weight at each position for overlap on the same and opposite
# sides, separately from simple membership of either extreme group.
restore_arms <- function(x,r) {
  q <- x[assign_rep==r]
  index <- match(q$landmark,d$landmark)
  stopifnot(!anyNA(index),!anyDuplicated(index))
  arms <- matrix(0,nrow(d),2L,dimnames=list(d$landmark,c("upper","lower")))
  arms[index,] <- as.matrix(q[,.(upper,lower)])
  stopifnot(max(abs(colSums(arms)-1))<1e-8)
  arms
}
common_mass <- function(w1,w2) {
  group1 <- rowSums(w1)>0
  group2 <- rowSums(w2)>0
  data.table(n=nrow(w1),n_first=sum(group1),n_second=sum(group2),common=sum(group1 & group2),
      mass_upper=sum(pmin(w1[,1L],w2[,1L])),mass_lower=sum(pmin(w1[,2L],w2[,2L])),
      opposite_upper=sum(pmin(w1[,1L],w2[,2L])),opposite_lower=sum(pmin(w1[,2L],w2[,1L])))
}

# 29t19.2  Remove a site from both arms and renormalize ----
# The contrast is the log2 ratio of weighted means or the difference
# of weighted log2(CPM + 0.25). Average the four adult pair changes.
omit_each_site <- function(y,w,method) {
  x <- if (method=="ratio") y else log2(y+.25)
  without <- function(weight) {
    value <- as.numeric(crossprod(weight,x))
    sweep(-x*weight,2L,value,"+")/(1-weight)
  }
  high <- without(w[,1L])
  low <- without(w[,2L])
  contrast <- if (method=="ratio") log2(high/low) else high-low
  stopifnot(all(is.finite(contrast)))
  rowMeans(contrast[,13:16]-contrast[,9:12])
}

# 29t19.3  Average weights before fitting, then compare the two fitted assignments ----
# The paired difference uses the same sample and chromosome draw in
# each assignment. An average of arm weights answers a separate question.
results <- influence <- samples <- list()
for (source in names(population_names)) {
  prefix <- file.path(out,paste0("takei_",population_names[[source]],"_"))
  allocation <- as.data.table(tsv_decimal(paste0(prefix,"weights.tsv.gz")))[rule=="conditional"]
  previous <- fread(paste0(prefix,"effects.tsv"))[rule=="conditional"]
  for (label in sort(unique(allocation$selection),method="radix")) {
    selected <- allocation[selection==label]
    a <- restore_arms(selected,1L)
    b <- restore_arms(selected,2L)
    overlap <- common_mass(a,b)
    assignments <- list(one=a,two=b,average=(a+b)/2)
    for (method in c("ratio","meanlog")) {
      fits <- list()
      for (rule in c(names(assignments),"two_minus_one")) {
        key <- data.table(source=source,selection=label,scale=method,rule=rule)
        if (rule=="two_minus_one") {
          v <- fits$two$observed-fits$one$observed
          draws <- fits$two$boot-fits$one$boot
          omitted <- fits$two$leave-fits$one$leave
        } else {
          w <- assignments[[rule]]
          fit <- site_response(y,w,d$chrom,method,boot=boot)
          v <- fit$observed
          draws <- fit$boot
          omitted <- omit_each_site(y,w,method)
          fits[[rule]] <- list(observed=v,boot=draws,leave=omitted)
        }
        test <- response_estimate(v,draws)
        if (rule %in% c("one","two")) {
          reference_rep <- match(rule,c("one","two"))
          old <- previous[selection==label & mode==method & assign_rep==reference_rep]
          stopifnot(nrow(old)==1L)
          for (field in c("early","adult","interaction","low","high"))
            stopifnot(abs(test[[field]]-old[[field]])<1e-8)
        }
        shift <- omitted-test$adult
        largest <- head(order(-abs(shift),method="radix"),10L)
        results[[length(results)+1L]] <- cbind(key,overlap,test,min_leave=min(omitted),
             max_leave=max(omitted),max_influence=max(abs(shift)),max_site=d$landmark[largest[1L]])
        influence[[length(influence)+1L]] <- cbind(key,d[largest,.(landmark,bin_id)],original=test$adult,
          omitted=omitted[largest],difference=shift[largest],first_upper=a[largest,1L],first_lower=a[largest,2L],
          second_upper=b[largest,1L],second_lower=b[largest,2L])
        measured <- data.table(summary=v,age=rep(c("P12","adult"),each=8L),
                     condition=rep(c("ctrl","mut"),each=4L,times=2L),rep=rep(1:4,4L))
        measured[,key:=colnames(y)]
        samples[[length(samples)+1L]] <- cbind(key,measured)
      }
    }
  }
}
summary <- rbindlist(results)
print(summary[source=="assigned" & selection=="both_marks" & scale=="ratio",
        .(rule,mass_upper,mass_lower,adult,adult_low,adult_high,adult_chr_low,adult_chr_high,min_leave,max_leave)])
write_precise(summary,file.path(out,"takei_paircheck_effects.tsv"))
write_precise(rbindlist(influence),file.path(out,"takei_paircheck_influence.tsv"))
write_precise(rbindlist(samples),file.path(out,"takei_paircheck_samples.tsv.gz"))
cat("Saved",nrow(summary),"assignment contrasts and their ten largest site influences in",out,"\n")
