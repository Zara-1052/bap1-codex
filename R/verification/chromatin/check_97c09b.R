source("verification/chromatin/discussion/check_display.R")

get_original <- function(name) read_source(file.path("../reviews/synthesis_contacts/results",paste0(name,".tsv")))
support_rows <- fresh("contact_pairs")
old <- get_original("support")[panel %in% support_rows$panel & band %in% support_rows$band,
    .(panel,band,all_bins,n_pairs=pairs)]
compare_tables("97c09b_possible",support_rows[,!"minimum_Mb"],old,c("panel","band"))
measured <- fresh("contact_preference")[panel!="hub_minus_ordinary"]
a <- get_original("by_library")[panel %in% support_rows$panel & band %in% support_rows$band & scheme=="balanced"]
# Relative tolerance of 1e-12 for the sum of millions of noninteger ICE weights.
compare_tables("97c09b_measured",measured,a[,names(measured),with=FALSE],c("sample","panel","band"),
      c("observed","conditional","preference"),atol=1e-12,rtol=1e-12)
x <- fresh("contact_changes")
fields <- setdiff(names(x),c("loss","loss_lo","loss_hi"))
b <- get_original("contrasts")[panel %in% x$panel & band %in% support_rows$band & scheme=="balanced" &
      metric=="preference" & comparison %in% c("adult","P13")]
keys <- c("panel","band","comparison")
# Keep 39i's 1e-9 absolute tolerance for the Welch t quantile and
# percentage transformation. Require identical signs and interval decisions.
compare_tables("97c09b_changes",x[,..fields],b[,..fields],keys,setdiff(fields,keys),
     atol=1e-9,thresholds=list(pct=0,pct_lo=0,pct_hi=0))
u <- x[panel=="hub"]
r <- x[panel=="hub_minus_ordinary" & band=="trans" & comparison=="adult"]
e <- x[panel=="early_hub" & comparison=="adult"]
p <- "contact_changes.tsv"
cells <- list(
 claim("N308","long cis minimum","3",support_rows[panel=="hub" & band=="long",minimum_Mb],-1,"contact_pairs.tsv","Mb"),
 claim("N308","P13 long preference","−21%",u[band=="long" & comparison=="P13",pct],0,p,"percent"),
 claim("N308","adult long preference","−24%",u[band=="long" & comparison=="adult",pct],0,p,"percent"),
 claim("N309","P13 trans preference","−23%",u[band=="trans" & comparison=="P13",pct],0,p,"percent"),
 claim("N309","adult trans preference","−25%",u[band=="trans" & comparison=="adult",pct],0,p,"percent"),
 claim("N311","early Hi-C day","13",unique(as.integer(sub("P","",measured[age!="adult",age]))),-1,"contact_preference.tsv","day"),
 claim("N419","adult trans ratio loss","22%",r$loss,0,p,"percent","Within each mouse, strong preference divided by ordinary preference."),
 claim("N419","adult trans ratio loss lower","13%",r$loss_lo,0,p,"percent"),
 claim("N419","adult trans ratio loss upper","31%",r$loss_hi,0,p,"percent"),
 claim("N429","early-defined strong, adult long loss","23%",e[band=="long",loss],0,p,"percent"),
 claim("N429","early-defined strong, adult trans loss","23%",e[band=="trans",loss],0,p,"percent"))
save_checks("97c09b",do.call(rbind,cells))
