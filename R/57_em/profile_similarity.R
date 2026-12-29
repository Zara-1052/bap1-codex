# 57_em/profile_similarity.R
# Compute a similarity with the same treatment of every chromosome
# omission. Negative fits and values outside the correlation range can
# occur when using crossed products from only two independent replicates.
source("57_em/linked_profiles.R")
partner_comparisons <- rbind(c(1,2),c(1,3),c(1,4),c(1,6),c(3,4),c(3,5),c(3,6),c(4,5),c(4,6))
adjust_changes <- function(z,x,y,adjust) {
  xx <- z[x,x,]
  yy <- z[y,y,]
  xy <- z[x,y,]
  if (adjust=="own_WT") {
    if (min(z[1,1,],z[4,4,])<=0) return(list(reason="nonpositive control second moment"))
    # Subtract a projection onto each study's own baseline profile.
    # Add back the overlap removed twice when expanding the product.
    a <- z[1,x,]/z[1,1,]
    b <- z[4,y,]/z[4,4,]
    xy <- xy-a*z[1,y,]-b*z[4,x,]+a*b*z[1,4,]
    xx <- xx-a*z[1,x,]
    yy <- yy-b*z[4,y,]
  } else if (adjust!="none") {
    # Apply the same control projection to both changes. A singular
    # or indefinite matrix fails this diagnostic for the entire result.
    keep <- if (adjust=="B_WT") 1L else c(1L,4L)
    for (k in 1:20) {
      gram <- matrix(z[keep,keep,k],length(keep))
      if (min(eigen(gram,symmetric=TRUE,only.values=TRUE)$values)<=1e-9)
        return(list(reason="nonpositive baseline moment matrix"))
      rhs <- matrix(z[keep,c(x,y),k],length(keep))
      fitted <- crossprod(rhs,solve(gram,rhs))
      xx[k] <- xx[k]-fitted[1,1]
      yy[k] <- yy[k]-fitted[2,2]
      xy[k] <- xy[k]-fitted[1,2]
    }
  }
  measures <- cbind(x2=xx,y2=yy,xy=xy)
  if (min(xx)>0) measures <- cbind(measures,y_on_x=xy/xx)
  if (min(yy)>0) measures <- cbind(measures,x_on_y=xy/yy,residual_x2=xx-xy^2/yy)
  reason <- NULL
  if (min(xx,yy)>0) {
    similarity <- xy/sqrt(xx*yy)
    measures <- cbind(measures,similarity=similarity)
    if (max(abs(similarity))>1) reason <- "absolute similarity above one in estimate or omission"
  } else reason <- "nonpositive norm, selected ratios unavailable"
  stopifnot(all(is.finite(measures)))
  list(measures=measures,reason=reason)
}
