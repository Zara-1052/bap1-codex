# From research/R after replay_67_genome.py and replay_67_identity.py
# Rscript verification/rna/check_67q.R
source("verification/rna/snp_checks.R")
source("shared/formats.R")
root <- "67_snp_blocks/genome"
genome <- "verification/rna/iterations/67_genome"
ll <- "verification/rna/iterations/67_identity"
data.table::setDTthreads(1L)
checks <- list()
set <- function(label,x,y,...) compare_sheet(x,y,label,...)
for (version in c("historical","ratio")) {
  directory <- file.path(root,version)
  source <- file.path(genome,version)
  for (file in c("genome_window_calls.tsv.gz","linked.tsv","pairwise_identity_mine.tsv",
                 "measurements.tsv.gz","genome_scan_tests.tsv.gz")) {
    x <- read67(file,directory)
    y <- read67(file,source)
    id <- paste(version,file)
    # R and NumPy read in the same window order. In particular
    # test all choices before matching by identity on the output.
    checks[[id]] <- set(id,x,y,atol=1e-12,rtol=1e-12,hits=c("p","fwer_perm"))
    if (version=="historical") {
      if (file=="genome_window_calls.tsv.gz") {
        reported <- read67(file,review67)
        fields <- setdiff(names(x),"r")
        checks$raw <- set("original sums and calls",x[fields],reported[fields],atol=0,rtol=0)
        z <- data.frame(x[c("lib","chrom","mb","a","nn","nq","r","call")],
                        historical=reported$r,delta=x$r-reported$r)
        changed <- as.numeric(sprintf("%.4g",z$r))!=reported$r
        print(z[which.max(abs(z$delta)),])
        cat(sum(changed),"rounded ratios differ, of",nrow(z),"library windows\n")
        write_precise(z[changed,],"verification/rna/67q_rounded_ratios.tsv.gz")
      }
      if (file %in% c("pairwise_identity_mine.tsv","genome_scan_tests.tsv.gz"))
        checks[[paste(file,"printed")]] <- release67(file,x,review67)
    }
  }
  x <- read67("carrier_table.tsv.gz",directory)
  y <- read67("matrix.tsv.gz",source)
  stopifnot(identical(names(x),names(y)))
  checks[[paste(version,"matrix")]] <- set(paste(version,"carrier matrix"),x,y,atol=0,rtol=0)
  expected <- read_npz(file.path(source,"draws.npz"))
  draws <- readRDS(file.path(directory,"draws.rds"))
  observed <- rbind(draws$observed=="mut",draws$labels)
  stopifnot(identical(colnames(observed),names(y)[-c(1:2)]),identical(dim(observed),dim(expected$calls)))
  codes <- t(draws$tables)
  codes[is.na(codes)] <- -1L
  stopifnot(identical(dim(codes),dim(expected$tables)))
  checks[[paste(version,"labels")]] <- set(paste(version,"animal assignments"),
      data.frame(mutant=as.vector(observed)),data.frame(mutant=as.vector(expected$calls)),atol=0,rtol=0)
  checks[[paste(version,"tables")]] <- set(paste(version,"all tables including missing"),
      data.frame(code=as.vector(codes)),data.frame(code=as.vector(expected$tables)),atol=0,rtol=0)
  mins <- read67("permutation_min.tsv",directory)
  checks[[paste(version,"minima")]] <- set(paste(version,"permutation minima"),
      data.frame(p=mins$historical),data.frame(p=expected$minp),atol=1e-12,rtol=1e-12,hits="p")
  print(quantile(mins$historical,.05))
  direct <- read67("integer_sensitivity.tsv.gz",directory)
  print(table(direct$crossed,useNA="ifany"))
}

for (version in c("published","recalculated")) {
  now <- file.path(root,"identity",version)
  source <- file.path(ll,version)
  scores <- read67("identity_ll.tsv",now)
  references <- read67("identity_ll.tsv",source)
  checks[[paste(version,"scores")]] <- set(paste(version,"likelihood totals"),scores,references,
    atol=1e-9,rtol=1e-9)
  if (version=="published") {
    rounded <- scores
    for (field in c("loglik","delta_ll_vs_best"))
      rounded[[field]] <- as.numeric(sprintf("%.2f",scores[[field]]))
    checks$ll_release <- release67("identity_ll.tsv",rounded,review67,digits=NULL)
  }
  terms <- read67("terms.tsv.gz",now)
  expected <- read67("terms.tsv.gz",source)
  checks[[paste(version,"terms")]] <- set(paste(version,"individual likelihood terms"),terms,expected,
    key=c("query","ref","chrom","mb"),atol=1e-10,rtol=1e-10)
  panel <- read67("panels.tsv",now)
  expected <- read67("panels.tsv",source)
  checks[[paste(version,"panels")]] <- set(paste(version,"panel and likelihood convention"),
    panel[names(expected)],expected,key=c("query","ref","panel","scope"),atol=1e-9,rtol=1e-9)
  stopifnot(all(subset(panel,panel=="RNA" & (sum_rank==1 | mean_rank==1))$linked))
}
published <- read67("identity_ll.tsv",file.path(root,"identity/published"))
recalculated <- read67("identity_ll.tsv",file.path(root,"identity/recalculated"))
delta <- merge(published,recalculated,by=c("query","ref"),suffixes=c("_archive","_recalculated"))
delta$change <- delta$loglik_recalculated-delta$loglik_archive
write_precise(delta,"verification/rna/67q_reread.tsv")
print(range(delta$change))
close <- subset(read67("close_pairs.tsv",root),method=="k6_binary")
archive <- read67("pairwise_identity_mine.tsv",review67)
j <- match(paste(close$first,close$second),paste(archive$lib1,archive$lib2))
stopifnot(all(close$carrier_either==archive$carrier_either[j]),all(close$different_carrier==archive$discordant[j]))
write_checks(do.call(rbind,checks),"verification/rna/67q.tsv")
