# 57_em/age_direction.R
# Use two external mice to determine direction independently of the
# measurements to be tested. Every value is an oriented percentage.
source("57_em/linked_profiles.R")
age_choices <- c("00","01","10","11")
age_selector <- function(he,age_pair) {
  choice <- as.integer(strsplit(age_pair,"")[[1L]])
  young <- 1L+choice[1]
  old <- 3L+choice[2]
  difference <- he[,old,]-he[,young,]
  contrast <- difference[,1]-difference[,2]
  high <- pmax(difference[,1],difference[,2])
  low <- pmin(difference[,1],difference[,2])
  strong <- abs(contrast)>=20-1e-7
  # Age20_both and age20_neither retain strict positive or negative
  # changes on BOTH sides. Zero on either strand belongs to neither rule.
  condition <- list(any=abs(contrast)>1e-7,age20=strong,age40=abs(contrast)>=40-1e-7,
     one_side=high>=20-1e-7 & abs(low)<=10+1e-7,age20_both=strong & low>0,
     age20_neither=strong & high<0)
  list(young=young,old=old,test_young=3L-young,test_old=7L-old,
       second=contrast<0,change=difference,rules=condition)
}

# For each endpoint the larger side is the one with a larger measured
# age change in the discovery pair. A fall on both sides is eligible.
oriented_age <- function(levels,selector,rows,scores,extra) {
  which_side <- 1L+selector$second[rows]
  if (!extra) levels <- levels[1:10]
  columns <- lapply(levels,function(y) {
    larger <- y[cbind(rows,which_side)]
    other <- y[cbind(rows,3L-which_side)]
    cbind(larger,other,gap=larger-other,mean=(larger+other)/2)
  })
  comparisons <- list(discovery=c("discover_young","discover_old"),age=c("test_young","test_old"),
         Bap1=c("E_control","E_mutant"),Bap1_M=c("E_control_M","E_mutant_M"),
         Bap1_F=c("E_control_F","E_mutant_F"),ageH=c("test_young_H","test_old_H"),
         Dnmt3a=c("Li_control","Li_mutant"))
  for (key in names(comparisons)) {
    pair <- comparisons[[key]]
    if (all(pair %in% names(columns))) columns[[key]] <- columns[[pair[2]]]-columns[[pair[1]]]
  }
  stopifnot(max(abs(columns$Bap1-(columns$Bap1_M+columns$Bap1_F)/2))<1e-8,
            min(columns$discovery[,"gap"])>0)
  for (name in names(columns)) colnames(columns[[name]]) <- paste(name,colnames(columns[[name]]),sep="_")
  forward <- which_side==1L
  z <- cbind(do.call(cbind,unname(columns)),larger_is_plus=forward,scores[rows,-1]*(2*forward-1))
  stopifnot(all(is.finite(z)))
  z
}
