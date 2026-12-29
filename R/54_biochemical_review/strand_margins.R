# 54_biochemical_review/strand_margins.R
# A margin is the mean percentage on one strand. Its assigned components
# are M (5mCG), H (5hmCG) and modified calls with unassigned chemistry.
# Untyped calls contribute to T. Unclassified reads were excluded in 58c.
source("shared/precision.R")

# Return the binary bounds and the separate lower bound on a difference
# of any kind, allowing the untyped calls to have either chemical identity.
# 'p' has rows T, M, H, untyped and columns favored, other.
discordance_bounds <- function(p) {
  f <- p["T","favored"]
  o <- p["T","other"]
  gap <- p[,"favored"] - p[,"other"]
  low <- abs(f-o)
  high <- min(f+o,200-f-o)
  # Any excess of a known state that even all opposite untyped calls
  # cannot cover guarantees some discordance in that direction.
  m_favored <- gap["M"] - p["untyped","other"]
  m_other <- -gap["M"] - p["untyped","favored"]
  h_favored <- gap["H"] - p["untyped","other"]
  h_other <- -gap["H"] - p["untyped","favored"]
  minimum <- max(low,m_favored,m_other,h_favored,h_other)
  data.frame(gap_T=gap["T"],gap_M=gap["M"],gap_H=gap["H"],gap_untyped=gap["untyped"],
             min_binary=low,max_binary=high,any_difference_at_least=minimum,row.names=NULL)
}

# Allocate each modified margin's M, H and untyped proportion across
# compatible cells. At one extreme every modification on the less
# modified side has a modified partner. At the other, overlap is minimal.
joint_example <- function(p,extreme) {
  f <- p["T","favored"]
  o <- p["T","other"]
  if (extreme=="low") {
    both <- min(f,o)
    neither <- 100-max(f,o)
    favored_only <- max(0,f-o)
    other_only <- max(0,o-f)
  } else if (extreme=="high") {
    both <- max(0,f+o-100)
    neither <- max(0,100-f-o)
    favored_only <- min(f,100-o)
    other_only <- min(o,100-f)
  } else stop("Supply low or high")
  assigned <- p[c("M","H","untyped"),]
  shares <- sweep(assigned,2,colSums(assigned),"/")
  states <- c("C","M","H","untyped")
  joint <- matrix(0,4,4,dimnames=list(favored=states,other=states))
  joint[1,1] <- neither
  joint[2:4,1] <- favored_only*shares[,1]
  joint[1,2:4] <- other_only*shares[,2]
  joint[2:4,2:4] <- both*outer(shares[,1],shares[,2])
  stopifnot(min(joint)>=0,abs(sum(joint)-100)<1e-10,
            max(abs(rowSums(joint)-c(100-f,assigned[,1])))<1e-10,
            max(abs(colSums(joint)-c(100-o,assigned[,2])))<1e-10)
  joint
}
