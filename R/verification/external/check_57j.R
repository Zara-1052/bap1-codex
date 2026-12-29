# Rscript verification/external/check_57j.R
source("verification/external/em_tests.R")
out <- "57_em/figures"
a <- read_tsv(file.path(em_reference,"figure_coefficients.tsv"))
b <- read_tsv(file.path(em_reference,"figure_strands.tsv"))
fields <- c("max_n","min_n","row","index","negative")
# Source plots use the printed 12-significant-digit tables at this step.
# At most half a last digit plus small arithmetic variation is allowed.
check_table <- function(name,ref,key) {
  value <- read_tsv(file.path(out,paste0(name,".tsv")))
  compare_tables(value,ref,name,key,setdiff(names(ref),c(key,fields)),1e-10,5e-12)
}
checks <- list(check_table("figure_coefficients",a,c("group","effect","response","coverage","term")),
               check_table("figure_strands",b,c("group","method","measure","rule")))
# Recreate each plotted point independently from the two frozen figure
# tables. Re-use the reference horizontal displacements and the original
# two decimal rounding for means and differences.
age <- c("gain","stable","loss")
panels <- c("gain_KR","gain_neither_noac","gain_Aclow","loss_ac_loss")
points <- read_tsv(file.path(out,"points.tsv"))
labels <- read_tsv(file.path(out,"labels.tsv"))
stopifnot(nrow(points)==72L,nrow(labels)==9L,!anyDuplicated(points[c("panel","group","series","mid","pair")]))
old <- lapply(seq_len(nrow(points)),function(i) {
  z <- points[i,]
  id <- match(z$pair,pair_labels)
  if (z$panel=="A") {
    j <- match(z$group,age)-1
    mid <- j+if (z$series=="ctrl") -.15 else .15
    row <- a[a$group==z$group & a$effect==z$series,]
    average <- row$value
    tag <- sprintf("%.2f",average)
  } else {
    if (z$panel=="B") {
      mid <- z$mid
      stopifnot(mid %in% 0:1,z$group=="gain")
      key <- paste(c("ctrl","mut")[mid+1L],z$series,sep="_")
    } else {
      mid <- match(z$group,panels)-1+if (z$series=="high") -.175 else .175
      key <- paste0(z$series,"_change")
    }
    row <- b[b$group==z$group & b$measure==key,]
    average <- row$estimate
    tag <- if (z$panel=="B") sprintf("%.2f",average) else sub("-","−",sprintf("%+.2f",average),fixed=TRUE)
  }
  stopifnot(nrow(row)==1L)
  data.frame(x=mid+seq(-.078,.078,length.out=4)[id],sex=c("M","M","F","F")[id],
        observed=row[[z$pair]],value=average,pool_lo=row$pool_lo,pool_hi=row$pool_hi,label=tag)
})
ref <- do.call(rbind,old)
checks$points <- compare_tables(points[names(ref)],ref,"points",numeric_fields=setdiff(names(ref),c("label","sex")),
                               atol=1e-10,rtol=5e-12)
num <- function(x) sub("-","−",sprintf("%+.2f",x),fixed=TRUE)
target <- c(sapply(age,function(k) paste("Δ",num(a$value[a$group==k & a$effect=="mut_minus_ctrl"]))),
            sapply(c("high","low"),function(s) {
              x <- b[b$group=="gain",]
              num(x$estimate[x$measure==paste0("mut_",s)]-x$estimate[x$measure==paste0("ctrl_",s)])
            }),
            sapply(panels,function(k) paste("Δ gap",num(b$estimate[b$group==k & b$measure=="gap_change"]))))
expected <- data.frame(panel=rep(c("A","B","C"),c(3,2,4)),x=c(0:2,.5,.5,0:3),
      series=c(rep("",3),"high","low",rep("",4)),label=unname(target))
labels$series[is.na(labels$series)] <- ""
checks$labels <- compare_tables(labels[names(expected)],expected,"labels",c("panel","x","series"))
first <- readLines("../logs/em_figure.log")
final <- readLines("../logs/em_figure_clean.log")
hash <- digest::digest(file="../investigations/em_strands/figure.py",algo="sha256")
stopifnot(any(grepl(hash,final)),!any(grepl(hash,first)),any(grepl("exit 0",first)))
save_comparison(do.call(rbind,checks),"verification/external/57j.tsv")
