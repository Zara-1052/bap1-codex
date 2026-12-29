# 68_amount/section_68nm01_amount_and_share.R
# Could H fall even while its share among modified calls rises?
# Unit: one CpG or a plus-minus gap within it, inside a selected 500 bp window.
# Inputs: 68ns01 linked counts, 53d preferences and a fixed simulation of zero strata.
# Outputs: tables/worked_window.tsv, worked_models.tsv and verify_{observed,simulated}.tsv.
# Working directory: research/R
# Rscript 68_amount/section_68nm01_amount_and_share.R

source("68_amount/analysis_sets.R")
dir.create(amount_tables,recursive=TRUE,showWarnings=FALSE)
d <- linked_chrom("chr14")
profile <- read_preferences()
sample <- "CBM2"
screen <- "loss_11"
variables <- c("A","B","TM","D1","gc","extra_cg")
seed <- 370091L

# 1. Start with normal losses in the first screen. A zero T contributes
# to H per valid call but cannot define a share among modified calls.
eligible <- eligible_cpgs(d,"primary",profile)
i <- which(eligible & d$masks[d$region,screen])
region <- d$region[i]
strands <- observed_strands(d$raw,i,sample)
y <- (strands$plus+strands$minus)/2
x <- sequence_matrix(profile,d$words[i],"dyad")
design <- local_design(x,region,"dyad")
components <- dyad_parts(design,y)
worked <- data.frame(chrom="chr14",start=d$start[region],pos=d$pos[i],
     word=profile$words[d$words[i]+1L],x[,variables],T=y[,"T"],H=y[,"H"],
     share=ifelse(y[,"T"]>0,y[,"H"]/y[,"T"],NA_real_),
     amount=components$amount,composition=y[,"H"]-components$amount,weight=design$weight)
first <- worked$start[which(is.na(worked$share))[1]]
print(worked[worked$start==first,])
write_precise(worked,file.path(amount_tables,"worked_window.tsv"))

# 2. Fit the same slopes for H and its two contributions. For the
# weighted share, the numerator is the composition cross-product but
# the predictor covariance also changes. The last column estimates
# percentage points of H per modified CG, per score SD.
m <- amount_terms(design,components)
ordinary <- solve(m$cov[variables,variables],m$cross[variables,c("H","amount","composition")])
share <- solve(m$tcov[variables,variables],m$cross[variables,"composition"])
model <- data.frame(predictor=variables,100*cbind(ordinary,share_weighted=share),row.names=NULL)
print(model)
write_precise(model,file.path(amount_tables,"worked_models.tsv"))

# 3. Check the projection against explicit window intercepts. The
# strand gap already removes its intercept. This small test uses all
# seven enzyme variables and compares the full vector of responses.
test_projection <- function(code,groups,counts,kind,positive,equal_sites) {
  x <- sequence_matrix(profile,code,kind)[,1:7]
  plus <- strand_rates(counts[,1,])
  minus <- strand_rates(counts[,2,])
  test <- local_design(x,groups,kind,equal_sites)
  stopifnot(qr(x)$rank==7L)
  if (kind=="dyad") {
    obs <- (plus+minus)/2
    terms <- dyad_parts(test,obs)
    matrix <- cbind(x,model.matrix(~0+factor(groups)))
    mass <- obs[,"T"]
    q <- ratio_or_zero(obs[,"H"],mass)
    portion <- numeric(length(q))
    for (g in unique(groups)) {
      rows <- groups==g
      if (sum(mass[rows])>0) portion[rows] <- sum(obs[rows,"H"])/sum(mass[rows])*mass[rows]
    }
  } else {
    obs <- plus-minus
    terms <- strand_parts(test,plus,minus)
    matrix <- x
    mass <- ratio_or_zero(2*plus[,"T"]*minus[,"T"],plus[,"T"]+minus[,"T"])
    q <- ratio_or_zero(plus[,"H"],plus[,"T"])-ratio_or_zero(minus[,"H"],minus[,"T"])
    portion <- obs[,"T"]*ratio_or_zero(plus[,"H"]+minus[,"H"],plus[,"T"]+minus[,"T"])
  }
  target <- cbind(obs,amount=portion,composition=obs[,"H"]-portion,share=if (positive) q else 0)
  moments <- amount_terms(test,terms,positive)
  direct <- lm.wfit(matrix,target,test$weight)$coefficients[1:7,]
  weighted <- lm.wfit(matrix,q,test$weight*mass)$coefficients[1:7]
  gap <- solve(moments$cov,moments$cross)-direct
  weighted_gap <- solve(moments$tcov,moments$cross[,"composition"])-weighted
  stopifnot(all(abs(gap)<=1e-10+1e-9*abs(direct)),
    all(abs(weighted_gap)<=1e-10+1e-9*abs(weighted)),
    max(abs(moments$ysum/moments$total[1]-apply(target,2,weighted.mean,w=test$weight)))<1e-10,
    abs(moments$total[3]/moments$total[2]-weighted.mean(q,test$weight*mass))<1e-10)
  data.frame(kind,n=nrow(x),tiles=length(unique(groups)),equal_sites,positive,
     zeros=sum(mass==0),max_gap=max(abs(gap)),max_gap_weighted=max(abs(weighted_gap)))
}

# 4. The simulated first tile deliberately has no modified call.
# NumPy reproduces the original integer draws. Every inclusion and
# assignment, including the zero total on every fifth minus strand, is in R.
np <- reticulate::import("numpy",convert=FALSE)
generator <- np$random$default_rng(seed)
sizes <- as.integer(reticulate::py_to_r(generator$integers(2L,15L,23L)))
sim_g <- rep(seq_along(sizes),sizes)
sim_code <- as.integer(reticulate::py_to_r(generator$integers(0L,4096L,length(sim_g))))
simulated <- reticulate::py_to_r(generator$integers(1L,21L,size=as.list(c(length(sim_g),2L,7L))))
for (mode in c("simulated","observed")) {
  checks <- list()
  for (positive in c(FALSE,TRUE)) {
    if (mode=="simulated") {
      g <- sim_g
      code <- sim_code
      counts <- simulated
      if (!positive) {
        counts[g==1L,,1:2] <- 0
        counts[seq(1,length(g),5),2,1:2] <- 0
      }
    } else {
      # Retain complete tiles spanning both assembly orientations.
      good <- eligible_cpgs(d,if (positive) "positive" else "primary",profile)
      choose <- function(take) head(unique(d$region[good & take]),22L)
      tiles <- c(choose(d$inverted),choose(!d$inverted))
      at <- which(good & d$region %in% tiles)
      g <- d$region[at]
      code <- d$words[at]
      counts <- d$raw[at,1,,]+d$raw[at,2,,]
    }
    for (kind in c("dyad","strand")) for (equal_sites in c(FALSE,TRUE)) {
      checks[[length(checks)+1L]] <- test_projection(code,g,counts,kind,positive,equal_sites)
    }
  }
  tests <- dplyr::bind_rows(checks)
  print(tests)
  write_precise(tests,file.path(amount_tables,paste0("verify_",mode,".tsv")))
}
cat("Saved worked slopes and projection tests to",amount_tables,"\n")
