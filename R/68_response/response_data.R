# 68_response/response_data.R
# Orient the normal mouse strand differences and assign the separate
# laboratory response pools. No Bap1 genotype is measured by nanopore.
source("68_orientation/oriented_rates.R")
response_tables <- "68_response/tables"
response_sets <- c("gain","loss","gain_both","gain_neither","gain_ac_loss","gain_ac","loss_ac","loss_ac_loss")
sequence_terms <- c("A","B","TM","D1","gc","extra_cg","abs_dA","abs_dTM","dA_x_dTM")
state_terms <- c("young_T","young_H","adult_T","adult_H","ont_T","ont_H")
state_pairs <- which(upper.tri(matrix(0,6,6),diag=TRUE),arr.ind=TRUE)
state_pairs <- state_pairs[order(state_pairs[,1],state_pairs[,2]),]
quadratic_terms <- paste(state_terms[state_pairs[,1]],state_terms[state_pairs[,2]],sep="*")
qc_names <- c("fail","nocall","diff","del","logdepth")
quality_terms <- c("lab_y_logdepth","lab_a_logdepth",
                as.vector(outer(qc_names,c("avg","A","TET"),function(q,x) paste(x,q,sep="_"))))
alignment <- c("A_align","TET_align")
negative <- c("shift_A","shift_TET")
one_mouse <- c(alignment,"TET_H","T","H")
mouse_terms <- as.vector(outer(one_mouse,c("2","3"),paste0))
chemical_marks <- c("total","H","M")
outcome_names <- c("normal","adult","P12","interaction","P12_ctrl","adult_ctrl","adult_mut")
responses <- as.vector(outer(outcome_names,chemical_marks,function(a,b) paste(b,a,sep="_")))
sex_responses <- as.vector(outer(c("F","M"),responses,function(a,b) paste(b,a,sep="_")))
response_terms <- c(sequence_terms,state_terms,quadratic_terms,quality_terms,alignment,"TET_H",negative,
                      mouse_terms,sex_responses)
magnitude <- c("abs_dT","abs_dH","across_dT","across_dH","abs_A_align","abs_TET_align","abs_A_H","abs_TET_H")
extra_preferences <- c("B_align","D1_align","E1_align","TH_align")
added_terms <- c(magnitude,extra_preferences)
stopifnot(!anyDuplicated(c(response_terms,added_terms)))

# Express each biochemical difference in units of the root mean
# square difference across all 4,096 oriented words, before observing
# the genome. TET alignment is positive when the preferred side has
# *less* total modified DNA. Its H effect uses the unnegated score.
word_orientation <- function(profile) {
  p <- sequence_matrix(profile,0:4095,"strand")[,1:7]
  sweep(p,2,sqrt(colMeans(p^2)),"/")
}
external_scores <- function(d,i,profile) {
  normal <- word_orientation(profile)
  code <- d$words[i]+1L
  align <- cbind(A=normal[code,"A"],TET= -normal[code,"TM"])
  shift <- d$shift[i]+1L
  displaced <- cbind(A=normal[shift,"A"],TET= -normal[shift,"TM"])
  seq <- cbind(profile$profiles["primary",code,sequence_terms[1:6]],
         abs(align),align[,1]*align[,2])
  colnames(seq) <- sequence_terms
  mice <- lapply(mouse_ids,function(id) observed_strands(d$raw,i,id))
  score <- function(x) {
    difference <- x$plus-x$minus
    average <- (x$plus+x$minus)/2
    y <- cbind(10*difference[,"T"]*align,-10*difference[,"H"]*align[,2],average[,c("T","H")])
    colnames(y) <- one_mouse
    y
  }
  a <- score(mice[[1]])
  b <- score(mice[[2]])
  pooled <- (a+b)/2
  # Pool mouse rates equally. Take log depth after the mouse mean,
  # before the strand difference. Scale each rejection fraction by 10.
  qualities <- function(x) {
    q <- x[,c("failed","no_call","different","deleted","valid")]
    q[,1:4] <- 10*q[,1:4]
    q[,5] <- log(q[,5])
    q
  }
  left <- (mice[[1]]$plus+mice[[2]]$plus)/2
  right <- (mice[[1]]$minus+mice[[2]]$minus)/2
  shifted <- 10*(left[,"T"]-right[,"T"])*displaced
  qp <- qualities(left)
  qm <- qualities(right)
  quality <- cbind((qp+qm)/2,(qp-qm)*align[,1],(qp-qm)*align[,2])
  colnames(quality) <- quality_terms[-(1:2)]
  exposure <- cbind(pooled[,1:3],shifted,a,b)
  colnames(exposure) <- c(alignment,"TET_H",negative,mouse_terms)
  # The exploratory follow-up examines absolute differences and
  # other scores after the signed association contradicted expectation.
  differences <- lapply(mice,function(x) 10*(x$plus-x$minus)[,c("T","H")])
  avg <- (differences[[1]]+differences[[2]])/2
  alternative <- cbind(abs(avg),differences[[1]]*differences[[2]],
     abs(avg[,1]*normal[code,c("A","TM")]),abs(avg[,2]*normal[code,c("A","TM")]),
     avg[,1]*normal[code,c("B","D1","E1","TH")])
  colnames(alternative) <- added_terms
  stopifnot(max(abs(abs(pooled[,1:2])-alternative[,5:6]))<1e-10)
  list(sequence=seq,ont=pooled[,4:5],quality=quality,exposure=exposure,additional=alternative)
}
# Calculate the held-out labeling contrasts from raw pool rates.
# Each outcome pair is female then male. Positive genotype effects
# are mutant minus control. Interaction is the adult minus P12 effect.
laboratory_scores <- function(d,i,key) {
  selection <- age_roles(as.integer(substr(key,1,1)),as.integer(substr(key,2,2)),dna_pools())
  s <- selection$screen
  pools <- selection$test
  stopifnot(!any(c(s,s+4L) %in% pools),all(pools==held_pools(key)))
  y <- d$lab[i,,,drop=FALSE]
  v <- y[,,"total"]+y[,,"C"]
  stopifnot(min(v)>0L,all(y[,,"M"]+y[,,"H"]<=y[,,"total"]))
  t <- y[,,"total"]/v
  h <- y[,,"H"]/v
  m <- y[,,"M"]/v
  early <- s[1:2]
  adult <- s[3:4]
  states <- cbind(rowMeans(t[,early]),rowMeans(h[,early]),rowMeans(t[,adult]),rowMeans(h[,adult]))
  depth <- log(cbind(rowMeans(v[,early]),rowMeans(v[,adult])))
  colnames(depth) <- quality_terms[1:2]
  outcome <- function(x) {
    py <- x[,pools[1,]]
    my <- x[,pools[2,]]
    pa <- x[,pools[3,]]
    ma <- x[,pools[4,]]
    100*cbind(pa-py,ma-pa,my-py,(ma-pa)-(my-py),py,pa,ma)
  }
  contrasts <- cbind(outcome(t),outcome(h),outcome(m))
  colnames(contrasts) <- sex_responses
  list(states=states,depth=depth,contrasts=contrasts)
}

# A strict subset changes coverage, local sequence and public
# calling quality together. Reapply a two-site minimum afterwards.
strict_sites <- function(d,profile) {
  valid <- d$raw[,,,1]+d$raw[,,,2]+d$raw[,,,3]
  n <- valid[,c(1,3),]+valid[,c(2,4),]
  f <- d$raw[,c(1,3),,5]+d$raw[,c(2,4),,5]
  rowSums(valid<8L)==0L & rowSums(f/(n+f)>.15)==0L &
     profile$profiles["primary",d$words+1L,"extra_cg"]<0 & !profile$risk[d$words+1L]
}
# Use actual neighbor positions to discard isolated survivors.
# The global tile identifier is sparse and chromosome-specific.
retained_pairs <- function(i,region) {
  if (length(i)<2L) return(integer())
  neighbor <- diff(region[i])==0
  i[c(FALSE,neighbor) | c(neighbor,FALSE)]
}
# Recenter T at 50% and H at 12.5% for all quadratic terms. All
# scaled state predictors are based on the screening controls or
# external mice. Outcome columns are separate and remain in points.
site_table <- function(d,i,key,external) {
  lab <- laboratory_scores(d,i,key)
  state <- cbind(lab$states,external$ont)
  scaled <- sweep(sweep(state,2,rep(c(2,4),3),"*"),2,rep(c(1,.5),3),"-")
  colnames(scaled) <- state_terms
  products <- scaled[,state_pairs[,1]]*scaled[,state_pairs[,2]]
  colnames(products) <- quadratic_terms
  tab <- cbind(external$sequence,scaled,products,lab$depth,external$quality,
               external$exposure,lab$contrasts)
  stopifnot(identical(colnames(tab),response_terms),all(is.finite(tab)))
  tab
}
