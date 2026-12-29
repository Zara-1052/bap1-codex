# From research/R after replay_62_integrated.py   Rscript verification/rna/check_62t.R
source("verification/rna/integrated_checks.R")
source("62_mixture_critique/pool_rescreen.R")
source("62_mixture_critique/strand_arithmetic.R")
frame <- pool_windows("55_regulatory/collections")
grid <- read62("rescreen_grid.rds")
plan <- read62("rescreen_pools.tsv")
balance <- read62("rescreen_matches.rds")
matches <- read62("rescreen_models.rds")
assignments <- read62("rescreen_assignments.tsv")
sites <- read62("rescreen_sites.tsv")
coverage <- read62("rescreen_depth.tsv.gz")
retained <- !is.na(sites$window)
index <- sites$site[retained]
stopifnot(all(grid$start==frame$start),all(grid$chrom==frame$chrom),all(grid$n==frame$n),
          nrow(grid)==1478795L,nrow(assignments)==40L)
first <- list(chrom=match(grid$chrom,autosomes),start=grid$start,
              pooled=read_responses(frame,"pooled","main")$flags,KR=grid$KR,Ac=grid$Ac)
observed <- lapply(names(first),function(field) digest_record("windows",field,first[[field]]))
for (prefix in names(dna_fields)) for (i in 0:15) {
  observed[[length(observed)+1L]] <- digest_record("windows",paste0(prefix,i),
    frame[[paste0(dna_fields[prefix],i)]],integer=FALSE)
}
comparison <- list()
for (i in seq_len(nrow(plan))) {
  label <- paste0("rescreen",i)
  job <- plan[i,]
  ref <- balance[[job$screen]]
  decisions <- list(gain=ref$gain-1L,selected=ref$index-1L,KR=ref$KR,bins=ref$bins,
    strata=ref$strata-1L,frequencies=ref$frequency,mass=ref$mass,weights=ref$weight,
    p12=c(job$early_F,job$early_M)-1L,adult=na.omit(c(job$adult_first,job$adult_second))-1L,
    test=job$test_control-1L)
  observed <- c(observed,lapply(names(decisions),function(field)
    digest_record(label,field,decisions[[field]],integer=field!="weights")))
}
d <- paired_strands()
stopifnot(identical(d$panel$pos0[sites$site]*1,sites$pos0*1),identical(sites$site,which(d$panel$background)))
full_em <- match(c(paste0("ctrl_",pair_labels),paste0("mut_",pair_labels)),d$samples$em)
em <- d$em_depth[index,full_em,]
assay <- list(window=sites$window[retained]-1L,pos=sites$pos0[retained],
              nuc=d$each[index,],em=pmin(em[,,1],em[,,2]))
observed <- c(observed,lapply(names(assay),function(field) digest_record("background",field,assay[[field]])))
ordered <- ordered_design(d$panel)
comparison[["background_design"]] <- check_matrix("background_design",ordered[index,],tol=0)
for (i in seq_len(nrow(plan))) {
  job <- plan[i,]
  normal <- sites$window[retained] %in% balance[[job$screen]]$gain
  joint <- coverage[coverage$pair==job$source,]
  stopifnot(identical(joint$site,index),all(joint$both==pmin(joint$evo,joint$em)))
  for (minimum in c(1L,3L)) {
    tag <- paste0("rescreen",i,"_",minimum)
    fit <- matches[[i]][[paste0("depth",minimum)]]
    stopifnot(fit$rank==7L,fit$condition<100,identical(index[normal & joint$both>=minimum],fit$sites))
    response <- paired_response(d,job$source,fit$sites)
    observed <- c(observed,list(digest_record(tag,"normal",normal),
      digest_record(tag,"screen",match(fit$sites,index)-1L),
      digest_record(tag,"response",response,integer=FALSE)))
    comparison[[tag]] <- check_matrix(tag,fit$coefficients)
    refit <- lm.fit(ordered[fit$sites,],response)$coefficients
    comparison[[paste(tag,"ordered")]] <- check_matrix(tag,refit)
    comparison[[paste(tag,"effect")]] <- check_matrix(paste(tag,"two orders"),fit$coefficients,refit)
  }
}
expected <- subset(digests,comparison %in% c("background","windows") | grepl("^rescreen",comparison))
check_digests(do.call(rbind,observed),expected,"62t_order_digests.tsv")
check_matrices(comparison,"62t_order_matrices.tsv")
checks <- list()
key <- c("exclude","source","discovery","P12")
for (raw in c(TRUE,FALSE)) for (file in c("rescreen_assignments.tsv","rescreen.tsv")) {
  k <- if (file=="rescreen.tsv") "exclude" else key
  actual <- read62(file)
  reference_table <- if(raw) read62(paste0("raw_",file),replay) else read62(file,reference)
  for (fit in c(FALSE,TRUE)) {
    columns <- c(k,setdiff(names(actual)[grepl("^coef_",names(actual))==fit],k))
    checks[[length(checks)+1L]] <- compare_sheet(actual[columns],reference_table[columns],
      paste(if(raw) "raw" else "archive",file,if(fit) "fit" else "amount"),k,signed=setdiff(columns,k),
      atol=if(fit) 1e-9 else 1e-12,rtol=if(fit) 1e-9 else if(raw) 1e-12 else 5.01e-11)
  }
}
replication <- read62("replication.tsv.gz","55_regulatory/tables")
base <- subset(replication,source=="pooled" & depth=="main" & age=="gain" & design=="difference" &
               weight=="four_states" & endpoint=="adult_effect")
unmodified <- subset(read62("rescreen.tsv"),exclude=="none")
point <- unlist(unmodified[c("KR_T","Ac_T","diff_T")],use.names=FALSE)
observed <- data.frame(arm=c("KR","Ac","KR_minus_Ac"),value=point)
checks[[9]] <- compare_sheet(observed,base[c("arm","value")],"55g connection","arm",signed="value")
write_checks(do.call(rbind,checks),file.path(products,"62t.tsv"))
