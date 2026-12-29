# 57_em/oriented_dyads.R
# Assign a strand before looking at EM percentages. Positive scores
# mean the higher-preference context is on the forward strand.
source("57_em/strand_model.R")
orient_dyads <- function(x) {
  a <- x[,"A"]
  t <- x[,"TM"]
  shift <- x[,"shift_A"]
  direction <- function(keep,score) list(keep=keep,sign=sign(score))
  list(all=direction(rep(TRUE,nrow(x)),rep(1,nrow(x))),
       strong=direction(abs(a)>=2,a),
       aligned=direction(abs(a)>=1 & sign(a)*t>=.5,a),
       opposed=direction(abs(a)>=1 & sign(a)*t<= -.5,a),
       strong_TET=direction(abs(t)>=1,t),
       shift=direction(abs(shift)>=1 & sign(shift)*x[,"shift_TM"]>=.5,shift))
}

# Each selected dyad remains one observation however many reads it has.
# For "all", high always means forward. For a directional selection it
# means the strand favored by that selector. Zero-based coordinates stay
# in panel. Keep the R row index here so it can recover every input.
strand_pairs <- function(data,pair,rows,signs) {
  stopifnot(length(rows)==length(signs),all(abs(signs)==1),pair %in% pair_labels)
  ids <- paste0(c("ctrl_","mut_"),pair)
  positive <- 1L+(signs<0)
  strand <- function(field,slot) {
    i <- match(ids,data$samples)
    cbind(ctrl=field[cbind(rows,i[1],slot)],mut=field[cbind(rows,i[2],slot)])
  }
  high <- strand(data$percent,positive)
  low <- strand(data$percent,3L-positive)
  depth <- log2(strand(data$depth,positive)/strand(data$depth,3L-positive))
  stopifnot(all(is.finite(high)),all(is.finite(low)),all(is.finite(depth)))
  list(rows=rows,sign=signs,high=high,low=low,depth=depth)
}

# Form per-site contributions before aggregation. P and Q are probabilities
# for independent draws from the two observed strand marginals. We never
# observe the joint modification state of the duplex in this assay.
paired_components <- function(pairs,design) {
  h <- pairs$high
  l <- pairs$low
  p <- h/100*(1-l/100)
  q <- l/100*(1-h/100)
  gap <- h-l
  stopifnot(max(abs(100*(p-q)-gap))<1e-8)
  change <- gap[,2]-gap[,1]
  dh <- h[,2]-h[,1]
  dl <- l[,2]-l[,1]
  dm <- (dh+dl)/2
  # A numerical guard excludes differences precisely on a five-point
  # boundary and treats equal percentages as a separate group.
  down <- function(z) z < -5-1e-8
  up <- function(z) z > 5+1e-8
  cbind(n=1,ctrl_high=h[,1],ctrl_low=l[,1],mut_high=h[,2],mut_low=l[,2],
        ctrl_higher=gap[,1]>1e-8,ctrl_lower=gap[,1]< -1e-8,ctrl_tied=abs(gap[,1])<=1e-8,
        mut_higher=gap[,2]>1e-8,mut_lower=gap[,2]< -1e-8,mut_tied=abs(gap[,2])<=1e-8,
        delta_high_down5=down(dh),delta_high_up5=up(dh),delta_low_down5=down(dl),delta_low_up5=up(dl),
        gap_up5=up(change),gap_down5=down(change),mean_up5=up(dm),mean_down5=down(dm),
        same_sign=(up(dh)&up(dl)) | (down(dh)&down(dl)),direction_exchange=down(dh)&up(dl),
        c_forward=p[,1],c_reverse=q[,1],m_forward=p[,2],m_reverse=q[,2],
        cross_F=p[,2]*q[,1],cross_R=q[,2]*p[,1],
        ctrl_ratio=pairs$depth[,1],mut_ratio=pairs$depth[,2],high_is_plus=pairs$sign>0,
        abs_A=abs(design[pairs$rows,"A"]),oriented_tm=pairs$sign*design[pairs$rows,"TM"])
}

# Sum first within each chromosome. For sparse classes a chromosome
# can be empty. Omitting that chromosome leaves the total unchanged.
em_sums <- function(matrix,chrom) {
  totals <- rowsum(matrix,chrom,reorder=TRUE)
  by_chrom <- matrix(0,19L,ncol(totals),dimnames=list(autosomes,colnames(totals)))
  by_chrom[as.integer(rownames(totals)),] <- totals
  jack_totals(by_chrom)
}

# Take ratios after averaging the probabilities. An increase in the
# fraction of discordant draws and a shift of those draws to the higher
# side have separable effects on the gap. Split the interaction equally.
gap_decomposition <- function(total) {
  a <- as.data.frame(total/total[,"n"])
  mean_c <- (a$ctrl_high+a$ctrl_low)/2
  mean_m <- (a$mut_high+a$mut_low)/2
  gap_c <- a$ctrl_high-a$ctrl_low
  gap_m <- a$mut_high-a$mut_low
  discord_c <- a$c_forward+a$c_reverse
  discord_m <- a$m_forward+a$m_reverse
  stopifnot(min(discord_c,discord_m,a$cross_F,a$cross_R)>0)
  alloc_c <- a$c_forward/discord_c
  alloc_m <- a$m_forward/discord_m
  frequency <- 100*(discord_m-discord_c)*(alloc_m+alloc_c-1)
  orientation <- 100*(alloc_m-alloc_c)*(discord_m+discord_c)
  stopifnot(max(abs(gap_m-gap_c-frequency-orientation))<1e-7,
            max(abs(a$ctrl_higher+a$ctrl_lower+a$ctrl_tied-1))<1e-10,
            max(abs(a$mut_higher+a$mut_lower+a$mut_tied-1))<1e-10)
  cbind(as.matrix(a[,-1]),ctrl_mean=mean_c,mut_mean=mean_m,mean_change=mean_m-mean_c,
        high_change=a$mut_high-a$ctrl_high,low_change=a$mut_low-a$ctrl_low,
        ctrl_gap=gap_c,mut_gap=gap_m,gap_change=gap_m-gap_c,ctrl_alloc=100*alloc_c,
        mut_alloc=100*alloc_m,alloc_change=100*(alloc_m-alloc_c),
        log2_cross=log2(a$cross_F/a$cross_R),delta_frequency=frequency,
        delta_orientation=orientation,ctrl_discordance=100*discord_c,
        mut_discordance=100*discord_m,depth_effect=a$mut_ratio-a$ctrl_ratio)
}
em_comparisons <- list(c("gain","stable"),c("gain","loss"),c("gain_KR","gain_Aclow"),
                       c("gain_KR","gain_neither_noac"),c("gain_Aclow","gain_neither_noac"),
                       c("gain_Aclow","loss_ac_loss"))
