# 57_em/section_57s_matched_outcomes.R
# Do differences in initial amount explain the stronger loss of strand preference?
# Unit: an EM dyad weighted within an assignment, then a paired group contrast.
# Inputs: 57a measurements, 57c scores, 57r matching weights, 57i unweighted slopes.
# Outputs: 57_em/tables/balance{,_screens}.tsv.gz and balance_omissions.rds.
# Working directory: research/R
# Rscript 57_em/section_57s_matched_outcomes.R

suppressPackageStartupMessages(library(dplyr))
source("57_em/matching_profiles.R")
data <- em_panel()
x <- readRDS(file.path(em_tables,"design.rds"))
matches <- readRDS(file.path(em_tables,"balance_weights.rds"))
inputs <- readRDS(file.path(em_tables,"matching_inputs.rds"))
chrom <- match(data$panel$chrom,autosomes)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
# Determine the side directly from measured activities. The same sequence
# on both strands must give a tie, including a self-complementary word.
# Section 57s2 shows what separate standardizations did to these ties.
words <- read_preferences()
activity <- readRDS("53_sequence/tables/methyltransferases.rds")$denovo
stopifnot(identical(activity$context,words$words))
direction <- sign(activity$A-activity$A[1L+words$complement])
orientation <- direction[1L+data$panel$code]
stopifnot(all(orientation[words$complement[1L+data$panel$code]==data$panel$code]==0L))
print(table(orientation))

# 1. Use the test batch for the response. Mean change plus half the
# oriented change gives the favored-side change. At a tied score both
# entries are the mean. This weighted comparison has no two-SD cutoff.
responses <- function(batch) {
  v <- data$percent[,batch_order(batch),]
  gap <- v[,,1]-v[,,2]
  ctrl <- (v[,1,]+v[,3,])/2
  mut <- (v[,2,]+v[,4,])/2
  C <- rowMeans(ctrl)
  M <- rowMeans(mut)
  D <- M-C
  C_gap <- ctrl[,1]-ctrl[,2]
  M_gap <- mut[,1]-mut[,2]
  D_gap <- M_gap-C_gap
  alt <- inputs$covariates[[batch]]
  level <- cbind(C,M,D,C_gap,M_gap,D_gap,other_C=alt$control,other_H=alt$control_H,
        other_D=alt$difference,other_gap=alt$em_gap,other_change=alt$em_change,
        unfavored_D=D-.5*orientation*D_gap,favored_D=D+.5*orientation*D_gap,
        strength=abs(x[,"A"]),common_mask=inputs$special,E_abs_gap=abs(alt$em_gap))
  slopes <- cbind(wt=C_gap,mut=M_gap,delta=D_gap,delta_M=gap[,2]-gap[,1],delta_F=gap[,4]-gap[,3])
  list(level=level,slopes=slopes)
}
first <- matches[["11"]][["gain stable level_change"]]
answers <- responses(first$info$test_batch)
i <- first$rows[first$case & first$weight>0]
w <- first$weight[first$case & first$weight>0]
print(head(data.frame(data$panel[i,1:3],weight=w,answers$level[i,1:6])))
print(colSums(answers$level[i,]*w))

# 2. Fix the weights estimated on all autosomes. When dropping one
# chromosome renormalize the retained weights and refit all slopes.
# The genomic interval is conditional on these matching decisions.
weighted_responses <- function(matrix,level,slope,ch,weight) {
  stopifnot(min(weight)>=0,abs(sum(weight)-1)<1e-9,all(is.finite(level)),all(is.finite(slope)))
  totals <- em_sums(weight*cbind(n=1,level),ch)
  stopifnot(min(totals[,1])>.5)
  means <- totals[,-1]/totals[,1]
  cells <- split(seq_along(ch),factor(ch,levels=1:19))
  combined <- cbind(matrix,slope)
  products <- vapply(cells,function(i) crossprod(matrix[i,,drop=FALSE]*weight[i],
                    combined[i,,drop=FALSE]),matrix(0,ncol(matrix),ncol(combined)))
  dimnames(products) <- list(colnames(matrix),colnames(combined),autosomes)
  gram <- omit_products(products)
  # This block is rectangular. The first seven columns are X'WX and
  # the remaining columns are X'WY for the five different responses.
  fit <- moment_fit(gram,1:7,8:12)
  direct <- lm.wfit(matrix,slope,weight)
  stopifnot(max(abs(fit[,,1]-direct$coefficients))<1e-7,
            max(abs(fit[,2,]-fit[,1,]-fit[,3,]))<1e-9,
            max(abs((fit[,4,]+fit[,5,])/2-fit[,3,]))<1e-9)
  coefficients <- t(matrix(fit,nrow=35L))
  colnames(coefficients) <- paste(rep(colnames(slope),each=7),colnames(matrix),sep="_")
  cbind(means,coefficients)
}

# 3. Use the identical chromosome deletion for both arms. A change in
# the matched population can change the apparent slope in either arm.
measure_screen <- function(screen) {
  outcomes <- responses(test_batch(screen))
  fits <- records <- list()
  for (name in names(matches[[screen]])) {
    match <- matches[[screen]][[name]]
    i <- match$rows
    weight <- match$weight
    measure <- function(use) weighted_responses(x[i,],outcomes$level[i,],outcomes$slopes[i,],
                                                chrom[i],weight*use)
    case <- measure(match$case)
    other <- measure(!match$case)
    if (match$info$model=="unweighted") {
      observed <- colMeans(outcomes$level[i[match$case],])
      stopifnot(max(abs(case[1,names(observed)]-observed))<1e-7)
    }
    result <- list(case=case,other=other,difference=case-other)
    for (arm in names(result)) {
      key <- paste(name,arm)
      fits[[key]] <- result[[arm]]
      records[[key]] <- data.frame(match$info,arm,t(result[[arm]][1,]),row.names=NULL)
    }
  }
  cat(screen,length(records),"arm and difference fits\n")
  list(table=bind_rows(records),fits=fits)
}
results <- parallel::mclapply(age_screens,measure_screen,mc.cores=min(4L,workers))
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(results[[bad[1]]])
names(results) <- age_screens
by_screen <- bind_rows(lapply(results,"[[","table"))
fits <- lapply(results,"[[","fits")

# 4. Average the four assignments, retaining their range. Recover
# each unweighted slope contrast a second way before reading the matches.
summary <- bind_rows(lapply(names(fits[[1]]),function(key) {
  parts <- strsplit(key," ",fixed=TRUE)[[1]]
  z <- fold_interval(lapply(fits,"[[",key))
  data.frame(case=parts[1],other=parts[2],model=parts[3],arm=parts[4],
             endpoint=z$measure,z[c("value","lo","hi")],smallest=z$min_split,largest=z$max_split)
}))
prior <- read.delim(file.path(em_tables,"side_slopes.tsv.gz"))
slopes <- filter(prior,rule=="all3",method=="difference",measure=="A")
initial <- filter(summary,model=="unweighted",arm=="difference",endpoint=="delta_A")
group <- paste(initial$case,initial$other,sep="_minus_")
stopifnot(nrow(initial)==5L,max(abs(initial$value-slopes$estimate[match(group,slopes$group)]))<1e-8)
print(summary %>% filter(arm=="difference",endpoint=="delta_A",case=="gain" & other=="stable" |
            case=="gain_KR" & other=="gain_Aclow") %>% select(case,other,model,value,lo,hi))
write_precise(by_screen,file.path(em_tables,"balance_screens.tsv.gz"))
write_precise(summary,file.path(em_tables,"balance.tsv.gz"))
saveRDS(fits,file.path(em_tables,"balance_omissions.rds"))
cat(nrow(summary),"matched measurements and intervals saved in",em_tables,"\n")
