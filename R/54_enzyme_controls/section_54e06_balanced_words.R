# 54_enzyme_controls/section_54e06_balanced_words.R
# Is the measured hairpin gap stable when opposite words contribute equally?
# Unit: a paired read or a sequence context represented in both orientations.
# Inputs: 54e04 biochemical scores and 54e05 paired calls.
# Outputs: tables/balanced/{flank_qc,fits,profiles,dnmt3a}.tsv and diagnostics.
# Working directory: research/R
# Rscript 54_enzyme_controls/section_54e06_balanced_words.R

suppressPackageStartupMessages(library(dplyr))
source("54_enzyme_controls/enzyme_inputs.R")
source("54_enzyme_controls/hairpin_calls.R")
folder <- file.path(enzyme_tables,"balanced")
dir.create(folder,showWarnings=FALSE)
scores <- read_control("biochemical_scores.tsv.gz")
samples <- readRDS(file.path(enzyme_tables,"hairpin/reads.rds"))
published <- data.frame(file=c("dukatz_r1","dukatz_r2","dukatz_control"),
             published_C=c(19273,20569,68),published_reads=c(39109,39395,35037))

# 1. Compare mean gaps and regression slopes in the same units.
# After collapsing to a context, give each complete word one vote.
fit_gap <- function(name,scope,n,left,right,x) {
  y <- 100*(left-right)
  fit <- lm.fit(cbind(intercept=1,x),y)
  stopifnot(fit$rank==ncol(x)+1L)
  out <- data.frame(file=name,scope,rows=n,n_design_rows=nrow(x),raw_gap_pp=mean(y),
           mean_dA=mean(x[,"A"]),as.list(fit$coefficients))
  sets <- subsets(x)
  for (tag in c("strong_A","aligned","opposed")) {
    selected <- sets[[tag]]
    out[[paste0(tag,"_gap_pp")]] <- mean((sign(x[,"A"])*y)[selected])
  }
  if (scope %in% c("balanced_left","balanced_right")) out$raw_gap_pp <- out$intercept <- NA_real_
  out
}
quality <- fits <- profiles <- diagnostics <- list()
for (name in published$file) {
  d <- samples[[name]]$kept
  for (depth in 0:10) {
    x <- d[d$n_max>=depth,]
    quality[[length(quality)+1L]] <- data.frame(file=name,flank=depth,reads=nrow(x),
                                         left_C=sum(x$left),right_C=sum(x$right))
  }

  # 2. Use the longest compatible flank. Compare the main regression
  # with extra outer scores and removal of every repeated 22-mer.
  x <- d[d$n_max==10,]
  full <- x$original
  central <- substr(full,8,15)
  far <- paste0(substr(full,2,4),"CG",substr(full,19,21))
  main <- score_matrix(central,scores)
  extra <- score_matrix(far,scores)[,c("A","TM")]
  colnames(extra) <- c("far_A","far_TM")
  single <- !duplicated(full) & !duplicated(full,fromLast=TRUE)
  fits[[paste(name,"all")]] <- fit_gap(name,"all",nrow(x),x$left,x$right,main)
  fits[[paste(name,"outer")]] <- fit_gap(name,"plus_outer",nrow(x),x$left,x$right,cbind(main,extra))
  fits[[paste(name,"single")]] <- fit_gap(name,"no_repeated_22mer",sum(single),
                                         x$left[single],x$right[single],main[single,])

  # 3. For a given word average its left-hand proportion and the
  # right-hand proportion of its reverse complement. Lack of a
  # complementary word is missing support, never a zero fraction.
  for (bases in c(6,8)) {
    word <- if (bases==6) substr(central,2,7) else central
    z <- data.frame(word,left=x$left,right=x$right) %>% group_by(word) %>%
       summarize(n=n(),left=sum(left),right=sum(right),.groups="drop") %>%
       mutate(rc=reverse_word(word),bases=bases,file=name,
              n_rc=n[match(rc,word)],right_rc=right[match(rc,word)],
              probability=.5*(left/n+right_rc/n_rc))
    profiles[[paste(name,bases)]] <- z
    if (bases==6) next
    common <- filter(z,!is.na(probability))
    left <- common$left/common$n
    right <- common$right/common$n
    shared <- score_matrix(common$word,scores)
    n <- sum(common$n)
    fits[[paste(name,"balanced")]] <- fit_gap(name,"balanced",n,left,right,shared)
    fits[[paste(name,"left")]] <- fit_gap(name,"balanced_left",n,2*left,0*right,shared)
    fits[[paste(name,"right")]] <- fit_gap(name,"balanced_right",n,0*left,2*right,shared)
    diagnostics[[name]] <- data.frame(file=name,unique_22mers=n_distinct(full),missing=4096-nrow(z),
                     unmatched=nrow(z)-nrow(common),nominal_left=samples[[name]]$nominal[1],
                     nominal_right=samples[[name]]$nominal[2])
  }
}
records <- bind_rows(profiles)
balance <- bind_rows(fits)
print(select(balance,file,scope,rows,n_design_rows,A,B,TM,D1))
print(bind_rows(diagnostics))

# 4. Standardize the unweighted two-reaction average on six-mers.
# Separate centering of the orientations is unnecessary here.
six <- records %>% filter(bases==6) %>% select(word,file,probability) %>%
       tidyr::pivot_wider(names_from=file,values_from=probability) %>% arrange(word,.locale="C")
stopifnot(identical(six$word,hexamers),!anyNA(six))
raw <- as.matrix(six[published$file])
print(cor(raw))
print(cor(raw-raw[rc,]))
six$mean <- (six$dukatz_r1+six$dukatz_r2)/2
six$rc <- reverse_word(six$word)
six$z <- (six$mean-mean(six$mean))/sqrt(mean((six$mean-mean(six$mean))^2))
six$difference_z <- six$z-six$z[match(six$rc,six$word)]
write_precise(left_join(bind_rows(quality),published,by="file"),file.path(folder,"flank_qc.tsv"))
write_precise(records,file.path(folder,"profiles.tsv"))
write_precise(balance,file.path(folder,"fits.tsv"))
write_precise(bind_rows(diagnostics),file.path(folder,"diagnostics.tsv"))
write_precise(six,file.path(folder,"dnmt3a.tsv"),digits=12L)
saveRDS(six,file.path(folder,"full_scores.rds"))
cat(nrow(records),"reaction contexts and",nrow(six),"consensus scores in",folder,"\n")
