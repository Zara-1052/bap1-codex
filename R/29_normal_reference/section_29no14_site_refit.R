# 29_normal_reference/section_29no14_site_refit.R
# Can the matched and continuous site results be recovered from individual count files?
# Unit    one 4,001 bp site measured in each of four normal and eight Bap1 H3K27me1 libraries
# Inputs  retained per-library Parquets and receipts, 29j01 sites, 29no05 counts, 29no08–12 estimates
# Outputs 29_normal_reference/tables/ normal_site_counts.tsv.gz, source receipts and 27 site refits
# From research/R in mariner_env run
# Rscript 29_normal_reference/section_29no14_site_refit.R

library(data.table)
setDTthreads(1L)
source("29_normal_reference/independent_checks.R")
source("shared/formats.R")
out <- "29_normal_reference/tables"
archive <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/raw_counts")
sites <- fread("29_joint/tables/joint_sites_all.tsv.gz")[,.(landmark,chrom,center)]
source_key <- fread(file.path(out,"normal_course_sources.tsv"))
s <- source_key[mark %in% c("normal","me1")]
normal <- s$mark=="normal"
main <- s[!normal]
stopifnot(nrow(sites)==4752L,!anyDuplicated(sites$landmark),!anyDuplicated(s$key),
      identical(normal,c(rep(TRUE,4L),rep(FALSE,8L))),
      identical(s$condition,rep(c("P12","P94","ctrl","mut"),times=c(2,2,4,4))))

# 29no14.1  Check file identity and each archived count ----
# Independent of the 29c11 recount, read integer counts at
# these same landmarks. An absent or duplicated key cannot
# be treated as a zero.
paths <- file.path(archive,paste0(s$key,".parquet"))
receipts <- list()
counts <- matrix(NA_real_,nrow(sites),nrow(s),dimnames=list(NULL,s$key))
for (j in seq_len(nrow(s))) {
  record <- jsonlite::fromJSON(file.path(archive,paste0(s$key[j],".json")))
  digest <- digest::digest(paths[j],file=TRUE,algo="sha256")
  stopifnot(record$key==s$key[j],record$sha256==digest,record$map30==s$map30[j])
  x <- read_parquet(paths[j],columns=c("landmark","map30_local"))
  i <- match(sites$landmark,x$landmark)
  if (anyNA(i)) print(sites[which(is.na(i))[1L]])
  stopifnot(!anyNA(i),!anyDuplicated(x$landmark),all(x$map30_local[i]>=0))
  counts[,j] <- x$map30_local[i]
  receipts[[j]] <- data.table(sample=record$key,source=record$source,sha256=digest,map30=record$map30,n=nrow(x))
}
fresh <- readRDS(file.path(out,"sites_measurements.rds"))
stopifnot(identical(fresh$d$landmark,sites$landmark),all(fresh$d$center==sites$center),
     all(counts==cbind(fresh$count$normal,fresh$count$me1)))
write_precise(cbind(sites,as.data.table(counts)),file.path(out,"normal_site_counts.tsv.gz"))
write_precise(rbindlist(receipts),file.path(out,"site_receipts.tsv"))

# 29no14.2  Remove the mature level directly from the age predictor ----
# The residual age contrast is orthogonal to mature signal.
# Regress each Bap1 library on it without fitting the other
# covariate again. This recovers the conditional coefficient.
cpm <- sweep(counts*1e6,2L,s$map30,"/")
values <- list(density=log2(cpm+.25),
    half=log2(sweep((counts+.5)*1e6,2L,s$map30,"/")),
    rank=(apply(cpm,2L,rank)-.5)/nrow(cpm))
projections <- fread(file.path(out,"normal_course_effects.tsv"),dec=".")[
                 population=="sites" & assignment=="ordered" & method=="observed"]
comparisons <- fread(file.path(out,"normal_matched_effects.tsv"),dec=".")[
                 population=="sites" & comparison=="original" & outcome=="me1"]
weights <- fread(file.path(out,"normal_matched_weights.tsv.gz"),dec=".")[population=="sites"]
checks <- list()
for (metric in names(values)) {
  M <- values[[metric]]
  z <- M[,!normal]
  late <- rowMeans(M[,3:4])
  age <- late-rowMeans(M[,1:2])
  age <- age-mean(age)
  endpoint <- late-mean(late)
  adjusted <- age-sum(age*endpoint)/sum(endpoint^2)*endpoint
  stopifnot(abs(sum(adjusted*endpoint))<1e-9)
  for (term_name in c("age","age_at_fixed_adult")) {
    v <- if (term_name=="age") age else adjusted
    coefficients <- as.numeric(crossprod(v,z))/sum(v^2)
    interval <- sample_interval(coefficients,main)
    error <- interval_gap(interval,projections[mode==metric & term==term_name])
    checks[[length(checks)+1L]] <- cbind(scale=metric,method=term_name,n=nrow(main),interval,max_abs_error=error)
  }

  # 29no14.3  Apply all seven saved weight pairs to the same counts ----
  matched <- comparisons[scale==metric]
  stopifnot(nrow(matched)==7L)
  for (i in seq_len(nrow(matched))) {
    row <- matched[i]
    w <- weights[scale==metric & rule==row$rule]
    w <- w[match(sites$landmark,landmark)]
    stopifnot(identical(sites$landmark,w$landmark),all(w$center==sites$center),identical(w$chrom,sites$chrom))
    keep <- row$held_me1=="both" | main$age==row$held_me1
    stopifnot(sum(keep) %in% c(4L,8L))
    score <- as.numeric(crossprod(w$upper-w$lower,z[,keep]))
    interval <- sample_interval(score,main[keep])
    error <- interval_gap(interval,row)
    checks[[length(checks)+1L]] <- cbind(scale=metric,method=row$rule,n=sum(keep),interval,max_abs_error=error)
  }
}
table <- rbindlist(checks)
stopifnot(nrow(table)==27L)
print(table)
write_precise(table,file.path(out,"normal_site_verification.tsv"))
cat("Saved",length(counts),"verified counts and",nrow(table),"checks in",out,"\n")
