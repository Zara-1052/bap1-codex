# 68_pairs/section_68nd09_uniform_error.R
# Could a fixed misclassification matrix reverse the sign of the H-share gap?
# Unit: high versus low TET preference in normal losses, by mouse, screen and omission.
# Inputs: 68nd01 weighted pair totals and 68nd08 control rates.
# Outputs: tables/calibration_{bounds,splits,omissions,simulation}.tsv.
# Working directory: research/R
# Rscript 68_pairs/section_68nd09_uniform_error.R

source("68_pairs/direct_pairs.R")
raw <- data.table::fread(file.path(pair_tables,"pairs_chrom.tsv.gz"),colClasses=c(split="character"),
                         data.table=FALSE)
comparison <- raw[raw$feature=="TM" & raw$group=="loss",]
reference <- read.delim(file.path(pair_tables,"illustrative_error.tsv"))
labels <- c(all="all",highGC=">70",lowerGC="≤70")
seed <- 73992L

# 1. Fix a shared matrix for C, M and H. For a positive determinant
# and positive discrimination of M from C, the share order depends
# on a cross-product after subtracting false positives a (T) and b (H).
# Since T falls with preference, b=a gives the smallest cross-product.
error_thresholds <- function(levels) {
  th <- levels[,"T_high"]
  tl <- levels[,"T_low"]
  hh <- levels[,"H_high"]
  hl <- levels[,"H_low"]
  dt <- th-tl
  dh <- hh-hl
  difference <- hh*tl-hl*th
  stopifnot(max(dt)<0,max(dh)<0,min(difference)>0,min(dh-dt)>0)
  critical <- difference/(dh-dt)
  stopifnot(min(critical)>0,all(critical<pmin(th,tl)),
            max(abs(difference-critical*dh+critical*dt))<1e-10)
  result <- cbind(observed_H_gap=dh,observed_T_gap=dt,observed_share_gap=100*difference/(th*tl),
      lambda_to_zero=dh/dt,minimum_false_T_to_zero=critical)
  for (label in names(labels)) {
    ref <- reference[reference$gc_upper==labels[label],]
    a <- ref$a
    b <- ref$b
    stopifnot(0<=b,b<=a,a<min(th))
    test <- cbind(share_cross_product=difference-a*dh+b*dt,
                  worst_share_cross_product=difference-a*dh+a*dt,
                  amount_expression=dh-ref$lambda*dt)
    colnames(test) <- paste(label,colnames(test),sep="_")
    result <- cbind(result,test)
  }
  result
}

# 2. Compute thresholds in each mouse before averaging them.
# An omitted chromosome changes both the high and low rates.
reported <- records <- list()
for (kind in c("dyad","strand")) {
  sub <- comparison[comparison$kind==kind,]
  sets <- list()
  for (mouse in mouse_ids) {
    estimates <- list()
    for (key in age_screens) {
      rows <- sub[sub$sample==mouse & sub$split==key,]
      stopifnot(setequal(rows$chrom,autosomes))
      sums <- jack_totals(fill_autosomes(rows,c("weight","T_high","T_low","H_high","H_low")))
      levels <- 100*sums[,-1]/sums[,1]
      thresholds <- error_thresholds(levels)
      estimates[[key]] <- thresholds
      records[[length(records)+1L]] <- data.frame(kind,sample=mouse,split=key,
        omission=rep(rownames(thresholds),times=ncol(thresholds)),
        quantity=rep(colnames(thresholds),each=nrow(thresholds)),value=as.vector(thresholds))
    }
    sets[[mouse]] <- estimates
  }
  average <- Map(function(x,y) (x+y)/2,sets$CBM2,sets$CBM3)
  reported[[kind]] <- data.frame(kind,quantity=colnames(average[[1]]),summarize_screens(average))
}
results <- do.call(rbind,reported)
detailed <- do.call(rbind,records)
print(subset(results,quantity %in% c("minimum_false_T_to_zero","lambda_to_zero","observed_H_gap")))
write_precise(results,file.path(pair_tables,"calibration_bounds.tsv"))
write_precise(detailed,file.path(pair_tables,"calibration_omissions.tsv"))
write_precise(detailed[detailed$omission=="full",setdiff(names(detailed),"omission")],
              file.path(pair_tables,"calibration_splits.tsv"))

# 3. Check the algebra independently on 100 simulated three-state
# detectors. The original generator supplies only Dirichlet draws.
rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(seed)
checks <- lapply(1:100,function(draw) {
  confusion <- t(vapply(1:3,function(i)
       as.numeric(reticulate::py_to_r(rng$dirichlet(20*diag(3)[i,]+1))),numeric(3)))
  true <- reticulate::py_to_r(rng$dirichlet(rep(1,3),size=8L))
  observed <- true %*% confusion
  rates <- cbind(T=rowSums(confusion[,2:3]),H=confusion[,3])
  transition <- t(rates[2:3,]-rates[1:2,])
  determinant <- det(transition)
  stopifnot(determinant>0,transition[1,1]>0)
  h <- true[,3]
  t <- true[,2]+true[,3]
  adjusted <- cbind(t,h)%*%t(transition)
  predicted <- sweep(adjusted,2,rates[1,],"+")
  error <- predicted-cbind(rowSums(observed[,2:3]),observed[,3])
  high <- seq(1,8,2)
  low <- high+1L
  product <- adjusted[high,2]*adjusted[low,1]-adjusted[low,2]*adjusted[high,1]
  expected <- determinant*(h[high]*t[low]-h[low]*t[high])
  diff <- predicted[high,]-predicted[low,]
  amount <- diff[,2]-(transition[2,1]/transition[1,1])*diff[,1]
  expected_h <- determinant/transition[1,1]*(h[high]-h[low])
  data.frame(draw,determinant,max_rate=max(abs(error)),max_share=max(abs(product-expected)),
                      max_amount=max(abs(amount-expected_h)))
})
simulation <- do.call(rbind,checks)
stopifnot(max(simulation[,3:5])<1e-12)
write_precise(simulation,file.path(pair_tables,"calibration_simulation.tsv"))
cat("Saved",nrow(results),"conditional thresholds and 100 device checks in",pair_tables,"\n")
