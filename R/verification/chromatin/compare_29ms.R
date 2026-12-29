# Verify exact split identities before assessing averaged estimates.
# Use 2e-10 for per-site logistic mass and the previously declared
# 29s limits for propagated estimates and effective sample sizes.
source("verification/chromatin/compare_29s.R")
source("verification/chromatin/directions_29s.R")
archive <- reference
marker_compare_root <- "29_marker_signals/tables"
marker_replay <- Sys.getenv("BAP1_MARKER_REPLAY")
chromosome_limits <- paste0(rep(c("early","adult","interaction"),each=2L),"_chr_",c("low","high"))
verify_marker_pick <- function(pick,info,folder) {
  n <- info$n
  source <- matrix(readBin(file.path(folder,paste0(info$index,".bin")),"double",n=n*4L,endian="little"),nrow=n)
  columns <- paste(pick$columns,collapse=",")
  if (!nzchar(columns)) columns <- NA_character_
  stopifnot(nrow(info)==1L,n==length(pick$landmark),identical(columns,info$columns))
  assigned <- paste0("ub_",source[,1L])
  id <- pick$landmark!=assigned
  arm <- pick$high!=source[,2L]
  support <- (pick$upper>0)!=(source[,3L]>0) | (pick$lower>0)!=(source[,4L]>0)
  error <- pmax(abs(pick$upper-source[,3L]),abs(pick$lower-source[,4L]))
  i <- which.max(error)
  data.table(index=info$index,source=info$source,group=info$match,split=info$split,n=n,
      identity=sum(id),arm=sum(arm),support=sum(support),max_weight=max(error),
      example=pick$landmark[i],reference=assigned[i])
}
verify_marker_series <- function(results,id) {
  t <- rbindlist(results)
  write_precise(t,file.path("verification/chromatin/fields",paste0(id,"_members.tsv")))
  print(t[,.(fits=.N,selected=sum(n),ids=sum(identity),arms=sum(arm),support=sum(support),
              weight=max(max_weight)),by=source])
  bad <- t[arm>0 | identity>0 | support>0 | max_weight>2e-10]
  if (nrow(bad)) {
    print(head(bad))
    stop("Mismatched individual assignments")
  }
}
