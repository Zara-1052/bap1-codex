# 68_response/section_68nb08_site_prediction_check.R
# Can explicit site-level fits and prediction errors recover the two focal groups?
# Unit: one held-out laboratory sex pair or one test chromosome in each of four assignments.
# Inputs: 68ns02 counts and 53d preference scores, with 68nb05–06 estimates for the internal check.
# Outputs: tables/validate_prediction.tsv and direct_test_errors.tsv.
# Working directory: research/R
# Rscript 68_response/section_68nb08_site_prediction_check.R

suppressPackageStartupMessages(library(dplyr))
source("68_response/held_out_predictions.R")
d <- tail_sites()
profile <- read_preferences()
individual <- read_response("phenotype_individual.tsv.gz")
summaries <- read_response("phenotype_predict.tsv.gz")
controls <- response_controls("primary","quality")
groups <- c("gain_both","loss_ac_loss")
predictions <- errors <- list()

# 1. Recreate the directional exposure and laboratory contrasts from
# the raw measurements. These offsets are one based in R. The held-out
# male and female pools must use matching batches within age.
for (group in groups) for (key in age_screens) {
  i <- which(d$masks[,paste(group,key,sep="_")])
  z <- site_table(d,i,key,external_scores(d,i,profile))
  delta <- profile$profiles["forward",,"A"]-profile$profiles["reverse",,"A"]
  individual_score <- function(first) {
    count <- d$raw[i,first,,]+d$raw[i,first+1L,,]
    rate <- (count[,,1]+count[,,2])/(count[,,1]+count[,,2]+count[,,3])
    10*(rate[,1]-rate[,2])*delta[d$words[i]+1L]/sqrt(mean(delta^2))
  }
  alignment_a <- (individual_score(1L)+individual_score(3L))/2
  stopifnot(max(abs(z[,"A_align"]-alignment_a))<1e-12)
  e <- as.integer(substr(key,1,1))
  a <- as.integer(substr(key,2,2))
  ctrl <- c(3-e,5-e,11-a,13-a)
  lab <- d$lab[i,,]
  percentage <- 100*lab[,,"total"]/(lab[,,"total"]+lab[,,"C"])
  contrast <- percentage[,ctrl+4]-percentage[,ctrl]
  stopifnot(max(abs(contrast-z[,c("total_P12_F","total_P12_M","total_adult_F","total_adult_M")]))<1e-10)

  # 2. Recover the full-data effects by direct QR on the site rows.
  # Remove the tile means of all inputs and
  # both target columns, then weight the residuals by 1/sqrt(n).
  x <- z[,c(controls,alignment)]
  matrix <- cbind(x,contrast[,3:4])
  g <- d$region[i]
  id <- match(g,unique(g))
  n <- tabulate(id)
  means <- rowsum(matrix,id,reorder=FALSE)/n
  residual <- (matrix-means[id,])/sqrt(n[id])
  design <- residual[,colnames(x)]
  outcome <- residual[,ncol(x)+1:2]
  slopes <- qr.coef(qr(design),outcome)[alignment,]
  expected <- individual %>% filter(version=="primary",model=="quality",outcome=="total_adult",
         .data$group==.env$group,split==as.integer(key)) %>%
         select(variable,sex,value) %>% tidyr::pivot_wider(names_from=sex,values_from=value)
  reference <- as.matrix(expected[match(alignment,expected$variable),c("F","M")])
  gap <- max(abs(slopes-reference))
  stopifnot(gap<1e-8)

  # 3. Predict the held-out response one site at a time and sum
  # squared errors directly. Compare against the block calculation.
  y <- rowMeans(outcome)
  folds <- (d$chrom[i]-1L)%%5L+1L
  loss <- lapply(1:5,function(k) {
    test <- folds==k
    error <- function(columns) {
      beta <- qr.coef(qr(design[!test,columns]),y[!test])
      prediction <- design[test,columns]%*%beta
      sum((y[test]-prediction)^2)
    }
    data.frame(group,split=key,fold=k,n_test=sum(test),base=error(controls),
               full=error(c(controls,alignment)),denominator=sum(y[test]^2))
  })
  table <- bind_rows(loss)
  errors[[length(errors)+1L]] <- table
  denominator <- sum(y*y)
  base <- sum(table$base)
  full <- sum(table$full)
  predictions[[length(predictions)+1L]] <- data.frame(group,split=key,sites=length(i),
     max_coefficient_error=gap,base=100*(1-base/denominator),plus_strand=100*(1-full/denominator),
     increment=100*(base-full)/denominator)
}
direct <- bind_rows(predictions)
for (group in groups) {
  average <- colMeans(direct[direct$group==group,prediction_fields])
  reported <- summaries %>% filter(version=="primary",model=="quality",sample=="mean",
               .data$group==.env$group,outcome=="total_adult")
  stopifnot(max(abs(average-reported$value[match(prediction_fields,reported$model_score)]))<1e-8)
}
print(direct)
write_precise(direct,file.path(response_tables,"validate_prediction.tsv"))
write_precise(bind_rows(errors),file.path(response_tables,"direct_test_errors.tsv"))
cat("Saved",nrow(direct),"direct validations in",response_tables,"\n")
