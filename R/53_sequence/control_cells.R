# 53_sequence/control_cells.R
# Match chemistry within physical windows. The last two specifications
# deliberately condition on mutation-associated outcomes in separate
# pools. They probe saturation and need different interpretations.
source("53_sequence/within_window.R")
basic_regions <- c("ub_gain","ub_other","ac_loss","ac_gain","ring_gain","atac_loss","atac_gain",
                   "P20_high","P20_low")
age_regions <- c("gain","loss","gain_both","loss_both","gain_neither","loss_neither","gain_ac",
                 "loss_ac","gain_ac_loss","loss_ac_loss")
chemistry_rules <- c("P12_total","adult_total","both_total","adult_T_and_H","both_T_and_H",
                      "adult_C_and_Mut","young_and_adult_both_genotypes")
audit_regions <- c("gain_ac_loss","loss_ac_loss","gain_both","gain_neither","loss_both","loss_neither",
                   "gain_ac","loss_ac")
# The ten or twenty point crossings are evaluated after eight decimal
# places. When using one measurement there are 20 bins of five points.
# In all cases exactly 100 belongs to the last regular bin.
chemical_bin <- function(y,roles,rule) {
  screen <- roles$screen
  stopifnot(!length(intersect(c(screen,screen+4L),as.vector(roles$test))))
  state <- function(index,k=1L) {
    columns <- (index-1L)*5L+k
    (y[,columns[1]]+y[,columns[2]])/2
  }
  early <- state(screen[1:2])
  late <- state(screen[3:4])
  columns <- switch(rule,P12_total=list(early),adult_total=list(late),both_total=list(early,late),
        adult_T_and_H=list(late,state(screen[3:4],3)),
        both_T_and_H=list(early,state(screen[1:2],3),late,state(screen[3:4],3)),
        adult_C_and_Mut=list(late,state(screen[3:4]+4L)),
        young_and_adult_both_genotypes=list(early,state(screen[1:2]+4L),late,state(screen[3:4]+4L)))
  levels <- 20L%/%length(columns)
  code <- integer(nrow(y))
  for (value in columns) {
    index <- pmin(levels-1L,as.integer(round(value*1e8)/1e8*levels/100))
    stopifnot(all(index>=0 & index<levels))
    code <- code*levels+index
  }
  stopifnot(max(code)<1000)
  code
}
# Return original observation indices ordered stably within cell.
# A singleton cannot distinguish sites at fixed measured chemistry.
shared_cells <- function(region,bin,keep) {
  cell <- region[keep]*1000+bin[keep]
  index <- order(cell,method="radix")
  cell <- cell[index]
  size <- rle(cell)$lengths
  allowed <- rep(size>=2L,size)
  use <- keep[index[allowed]]
  list(use=use,cell=cell[allowed],weight=rep(1/size[size>=2L],size[size>=2L]),
       tiles=length(unique(region[use])),dyads=length(use),cells=sum(size>=2L))
}
# Compare four restrictions. In the third the same sites carry their
# eventual cell weights but the intercept is still defined by window.
decompose_selection <- function(x,y,region,keep,block) {
  i <- block$use
  windows <- unique(region[i])
  eligible <- keep[region[keep] %in% windows]
  reduced <- x[i, ,drop=FALSE]
  obs <- y[i, ,drop=FALSE]
  z <- list(windows=within_moments(x[eligible, ,drop=FALSE],y[eligible, ,drop=FALSE],region[eligible]),
         sites=within_moments(reduced,obs,region[i]),
         weighted=within_moments(reduced,obs,region[i],weight=block$weight),
         within=within_moments(reduced,obs,block$cell,weight=block$weight))
  list(matrices=z,n=length(eligible))
}
