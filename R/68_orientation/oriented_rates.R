# 68_orientation/oriented_rates.R
# Reference orientation is mm10 plus then minus. Use the original
# word order even when a score favors the opposite side.
source("68_pairs/call_background.R")
orientation_tables <- "68_orientation/tables"
orientation_sets <- c("both","opposed","both_2","opposed_2","Astrong","TMstrong")
panel_chromosomes <- list(reserved=5:19,all=1:19)
orientation_methods <- c("unmatched","motif","other10","other5","self5")
orientation_terms <- c("A","B","TM","D1")
orientation_measures <- c("T","M","H","fail","nocall","different","valid","minT","maxT")
orientation_arms <- c("gain","loss")
response_file <- function(mouse) file.path(orientation_tables,paste0(mouse,"_levels.rds"))

# Give the two strands equal weight when computing the other mouse's
# composition. All fields except valid depth are in percentage points.
orientation_rates <- function(counts) {
  y <- strand_rates(counts)
  v <- y[,c("T","M","H","failed","no_call","different","valid")]
  v[,1:6] <- 100*v[,1:6]
  low <- v[,"T"]*(1-y[,"failed"])
  v <- cbind(v,minT=low,maxT=low+v[,"failed"])
  colnames(v) <- orientation_measures
  v
}
# A stratum preserves the full *written* 8-mer. When chemistry is
# matched, stabilize exact bin boundaries at ten decimal places,
# retaining 100 percent in the last bin.
chemistry_key <- function(code,y,method) {
  if (method %in% c("motif","unmatched")) return(code)
  n <- if (method=="other10") 10L else 20L
  averages <- if (method=="self5") (y[,c("plus_T","plus_H")]+y[,c("minus_T","minus_H")])/2 else
    y[,c("other_T","other_H")]
  bins <- floor(round(averages*n/100,10))
  bins[bins>=n] <- n-1L
  stopifnot(min(bins)>=0,all(bins[,2]<=bins[,1]))
  as.integer(code+4096L*(bins[,1]*n+bins[,2]))
}
# Six directional comparisons. Orient to DNMT3A except for the last,
# where TET itself defines the preferred side.
preference_classes <- function(x) {
  a <- x[,"A"]
  t <- x[,"TM"]
  forward <- ifelse(a<0,-1,1)
  use <- cbind(both=abs(a)>=1 & forward*t>=.5,opposed=abs(a)>=1 & forward*t<= -.5,
    both_2=abs(a)>=2 & forward*t>=1,opposed_2=abs(a)>=2 & forward*t<= -1,
    Astrong=abs(a)>=2,TMstrong=abs(t)>=1)
  direction <- matrix(forward,nrow(x),ncol(use),dimnames=list(NULL,colnames(use)))
  direction[,"TMstrong"] <- ifelse(t<0,-1,1)
  list(use=use,direction=direction)
}
