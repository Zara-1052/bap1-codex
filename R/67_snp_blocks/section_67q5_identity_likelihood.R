# 67_snp_blocks/section_67q5_identity_likelihood.R
# Does a full-depth RNA fingerprint predict a shallow H2AK119ub library from the same collection?
# Unit    One shared 1 Mb position in a query and a confident reference.
# Inputs  Published numerical inputs consumed by identity_ll.py and independent 67q ratio arithmetic.
# Outputs 67_snp_blocks/genome/identity/{published,recalculated}/{identity_ll.tsv,terms.tsv.gz}.
# From research/R run   Rscript 67_snp_blocks/section_67q5_identity_likelihood.R

source("shared/precision.R")
out <- Sys.getenv("SNP_SCAN_OUTPUT","67_snp_blocks/genome")
path <- "../reviews/opus_audit/snp_blocks/verify/results/genome_window_calls.tsv.gz"
queries <- paste0("H2AK119ubLate",c("Ctrl3","Ctrl4","Mut3","Mut4"))
references <- c(paste0("RNAseqLate",rep(c("Ctrl","Mut"),each=7),1:7),queries)
fields <- c("lib","chrom","mb","a","nn","nq","r")
data.table::setDTthreads(1L)
published <- data.table::fread(path,select=fields,data.table=FALSE)
recalculated <- data.table::fread(file.path(out,"historical/genome_window_calls.tsv.gz"),
                                  select=fields,data.table=FALSE)
# The identity analysis followed the four-digit genomic export.
for (field in c("a","nn","nq","r")) {
  recalculated[[field]] <- as.numeric(sprintf("%.4g",recalculated[[field]]))
}

# 1. Select windows on the *reference* only. References differ in
# depth, so the number of scored positions will depend on that choice.
# All 14 RNA libraries are candidates, including opposite genotypes.
state <- function(d) {
  call <- rep("none",nrow(d))
  ok <- d$nn>=150
  call[ok & d$r<.08] <- "B6"
  call[ok & d$r>=.75 & d$r<=1.3] <- "het"
  call[ok & d$r>=1.7] <- "hom"
  call
}

# 2. A B6 reference assigns a fixed error probability. For a
# heterozygous reference use half the frequency of classical strains
# carrying ALT, weighted by reference depth. Cap the homozygous
# model at 0.995. Round the *query's* capped observations to integers.
score_windows <- function(query,ref) {
  s <- state(ref)
  id <- function(x) paste(x$chrom,x$mb,sep=":")
  j <- match(id(ref),id(query))
  i <- which(s!="none" & !is.na(j))
  r <- ref[i,]
  q <- query[j[i],]
  support <- s[i]
  frequency <- r$nq/r$nn
  p <- ifelse(support=="B6",.003,ifelse(support=="het",.5*frequency,pmin(.995,frequency)))
  alt <- round(q$a)
  n <- round(q$nn)
  term <- dbinom(alt,n,p,log=TRUE)
  # Low-depth query windows contribute to the likelihood. The
  # contradiction criterion alone requires >=20 observations.
  measured <- q$nn>=20
  contradiction <- measured & ((support=="B6" & q$r>=.4) | (support!="B6" & q$r<.15))
  data.frame(chrom=r$chrom,mb=r$mb,query=q$lib,ref=r$lib,state=support,ref_fraction=frequency,
             p,alt,reads=n,log_probability=term,contradiction,measured)
}
example <- score_windows(subset(published,lib==queries[1]),subset(published,lib=="RNAseqLateCtrl6"))
print(head(subset(example,state!="B6")))

# 3. The historical script summed log probabilities, even though its
# header described per-window scores. Preserve those sums here and
# compare alternative denominators and common intersections in 67q6.
panels <- list(published=published,recalculated=recalculated)
for (version in names(panels)) {
  d <- panels[[version]]
  observations <- split(d[d$lib %in% references,],d$lib[d$lib %in% references])
  terms <- lapply(queries,function(id) {
    x <- observations[[id]]
    do.call(rbind,lapply(setdiff(references,id),function(r) score_windows(x,observations[[r]])))
  })
  all <- do.call(rbind,terms)
  valid <- with(all,data.frame(query,ref,windows=1L,
    ref_nonB6_windows_q_measured=as.integer(measured & state!="B6"),
    contradictions=as.integer(contradiction),loglik=log_probability))
  scores <- aggregate(cbind(windows,ref_nonB6_windows_q_measured,contradictions,loglik)~query+ref,valid,sum)
  scores$delta_ll_vs_best <- scores$loglik-ave(scores$loglik,scores$query,FUN=max)
  scores <- scores[order(scores$query,-scores$delta_ll_vs_best,method="radix"),]
  print(subset(scores,delta_ll_vs_best==0))
  where <- file.path(out,"identity",version)
  dir.create(where,recursive=TRUE,showWarnings=FALSE)
  write_precise(scores,file.path(where,"identity_ll.tsv"))
  write_precise(all,file.path(where,"terms.tsv.gz"))
  cat(nrow(all),"query-reference-window measurements saved to",where,"\n")
}
