# 45_acquisition/trajectories.R
# The saved tile numbers use zero-based sample offsets. Return ordinary
# one-based indices into the samples, retaining sex within every pair.
age_folds <- data.frame(early=c(1L,1L,2L,2L),late=c(1L,2L,1L,2L))
stage_names <- c("P12_ctrl","P12_mut","adult_ctrl","adult_mut")
age_groups <- c("gain20","loss20","stable","early30","adult30")
low_states <- c("neither","early","adult","both","mixed")
pair_fields <- c("P12_F","P12_M","adult_F","adult_M","int_F","int_M")
tile_units <- c("tiles","dyads","stretches")
read_500 <- function(chr) readRDS(file.path("45_acquisition/tiles",paste0(chr,".rds")))

age_roles <- function(early,late,pools) {
  screen <- c(early,early+2L,late+8L,late+10L)
  young <- c(3L-early,5L-early)
  adult <- c(11L-late,13L-late)
  test <- rbind(P12_ctrl=young,P12_mut=young+4L,adult_ctrl=adult,adult_mut=adult+4L)
  stopifnot(!length(intersect(screen,test)),length(unique(c(test)))==8,
            all(pools$condition[screen]=="control"),all(pools$sex[test[,1]]=="female"),
            all(pools$sex[test[,2]]=="male"),all(pools$stage[c(test)]==rep(c("P12","adult"),each=2)),
            all(pools$condition[c(test)]==rep(c("control","mutant"),4)))
  list(screen=screen,test=test)
}

# Return one row per tile, with the discovery contrast and the held-out
# percentages, changes and indicators. Positive means more in mutants.
trajectory_values <- function(x,early,late,pools) {
  roles <- age_roles(early,late,pools)
  at <- function(mark,i) x[[paste0(mark,i-1L)]]
  s <- roles$screen
  young <- (at("total",s[1]) + at("total",s[2])) / 2
  later <- (at("total",s[3]) + at("total",s[4])) / 2
  fields <- list(screen_early=young,screen_adult=later,screen=later-young)
  for (mark in c("mc","hmc","total","pooled")) {
    group <- function(k) (at(mark,roles$test[k,1])+at(mark,roles$test[k,2]))/2
    a <- group(1)
    b <- group(2)
    c <- group(3)
    d <- group(4)
    change <- list(P12_ctrl=a,P12_mut=b,adult_ctrl=c,adult_mut=d,P12=b-a,adult=d-c,
                   normal=c-a,mut_age=d-b,interaction=(d-b)-(c-a))
    if (mark=="pooled") {
      mark <- "weighted"
      change <- change[c("P12","adult","interaction")]
    }
    fields[paste(mark,names(change),sep="_")] <- change
    if (mark=="total") {
      for (sex in 1:2) {
        i <- roles$test[,sex]
        e <- at(mark,i[2])-at(mark,i[1])
        l <- at(mark,i[4])-at(mark,i[3])
        fields[pair_fields[c(sex,sex+2L,sex+4L)]] <- list(e,l,l-e)
      }
      stopifnot(max(abs(change$interaction-(fields$int_F+fields$int_M)/2)) < 1e-7)
    }
  }
  # The five-point site classification tolerated 1e-6 points at a boundary.
  # The separate two-pair rule used strict comparisons with five.
  for (key in c("adult","interaction","normal")) {
    effect <- fields[[paste0("total_",key)]]
    fields[[paste0(key,"_down5")]] <- as.integer(effect < -5-1e-6)
    fields[[paste0(key,"_up5")]] <- as.integer(effect > 5+1e-6)
  }
  fields$adult_trunc_loss <- pmax(0,-fields$total_adult)
  fields$adult_trunc_gain <- pmax(0,fields$total_adult)
  fields$int_trunc_loss <- pmax(0,-fields$total_interaction)
  fields$int_trunc_gain <- pmax(0,fields$total_interaction)
  fields$separated5 <- as.integer(pmin(fields$adult_F,fields$adult_M)>5)
  fields$negative5 <- as.integer(pmax(fields$adult_F,fields$adult_M)< -5)
  as.data.frame(fields)
}

# Normal trajectory, low-region membership and alternative eligibility
# rules. The primary support threshold is independent of the age change.
trajectory_sets <- function(x,values,early,late) {
  screen <- values$screen
  eligible <- x$n >= 5L
  rules <- list(gain20=screen>=20,loss20=screen<= -20,stable=abs(screen)<=5)
  for (cut in c(30,50)) {
    code <- x[[paste0("s",cut,"_",early,late)]]
    for (i in seq_along(low_states)) rules[[paste0(low_states[i],cut)]] <- code==(i-1L)
  }
  all <- c(list(all=rep(TRUE,nrow(x))),rules[age_groups])
  primary <- c(list(all=eligible),lapply(rules,function(v) eligible & v))
  for (k in c(10,30)) {
    primary[[paste0("gain",k)]] <- eligible & screen >= k
    primary[[paste0("loss",k)]] <- eligible & screen <= -k
  }
  steps <- c(-Inf,-40,-30,-20,-15,-10,-5,0,5,10,15,20,30,40,Inf)
  ranges <- list()
  for (i in seq_len(length(steps)-1L)) {
    label <- tolower(paste(steps[i],steps[i+1],sep="_"))
    ranges[[label]] <- eligible & screen>=steps[i] & screen<steps[i+1]
  }
  other <- list(five_depth=x$n5>=5 & x$n5==x$n, ten_CG=x$n>=10,
      visible=x$visible==500 & x$masked_cg==0, mostly_hidden=x$visible<250,
      wide=x$wide, no_ring=!x$ring_tested, no_ring_ub=!x$ring_tested & !x$ub_tested,
      no_gain=!x$ring_gain & !x$ub_gain, ring_gain=x$ring_gain, ub_gain=x$ub_gain,
      ring_and_ub_gain=x$ring_gain & x$ub_gain,ring_others=x$ring_tested & !x$ring_gain & !x$ring_loss,
      atac_gain=x$atac_gain,atac_loss=x$atac_loss)
  panels <- list(all=all,primary=primary,range=ranges)
  for (name in names(other)) {
    keep <- other[[name]] & eligible
    panels[[name]] <- c(lapply(rules[age_groups],function(v) v & keep),list(all=keep))
  }
  for (label in paste0(low_states,30)) {
    panels[[paste0("stratum_",label)]] <- lapply(primary[c("gain20","loss20")],
                                                function(v) v & rules[[label]])
  }
  panels
}

# Tile weights are the default. With dyad weights, a tile containing ten
# measured CpGs contributes twice as much as one containing five. For
# stretches, a consecutive run has one vote shared among its member tiles.
chromosome_totals <- function(x,values,early,late,panels) {
  mat <- as.matrix(values)
  stopifnot(all(is.finite(mat)),all(diff(x$start)>0L),length(unique(x$chrom))==1L)
  rows <- list()
  for (panel in names(panels)) for (group in names(panels[[panel]])) {
    at <- which(panels[[panel]][[group]])
    if (!length(at)) next
    starts <- x$start[at]
    run <- cumsum(c(TRUE,diff(starts)>500L))
    counts <- x$n[at]
    header <- data.frame(chrom=x$chrom[1],early,late,panel,group,tiles=length(at),dyads=sum(counts),
                         stretches=max(run))
    y <- mat[at, ,drop=FALSE]
    sums <- rbind(tiles=colSums(y))
    if ((panel %in% c("all","primary") && group %in% c("all",age_groups)) ||
        panel %in% c("ring_gain","ub_gain","active_marks")) {
      w <- 1 / tabulate(run)[run]
      stopifnot(abs(sum(w)-max(run))<1e-6)
      sums <- rbind(sums,dyads=as.vector(crossprod(counts,y)),stretches=as.vector(crossprod(w,y)))
    }
    rows[[length(rows)+1L]] <- data.frame(header,unit=rownames(sums),sums,row.names=NULL)
  }
  dplyr::bind_rows(rows)
}
