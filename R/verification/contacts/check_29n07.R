source("verification/contacts/compare.R")
out <- "29_contacts/tables"
old <- "../investigations/polycomb/results"
scopes <- c("training","holdout","all")
source <- rbindlist(setNames(lapply(scopes,function(scope) fread(file.path(old,paste0("contact_models_",scope,".tsv")))),scopes),idcol="scope")
gains <- source[,{
  diff <- q2[model=="observed"]-q2[model=="linear"]
  list(n=n[1],first=diff[1],second=diff[2],mean_added=mean(diff),
       displaced=mean(q2[model=="displace"]-q2[model=="linear"]),
       remote=mean(q2[model=="remote"]-q2[model=="linear"]))
},by=.(scope,method,adjust,partner)]
x <- fread(file.path(out,"contact_increment.tsv"))
record <- x[scope=="training" & method=="P13_ice_ctrl" & adjust=="full" & partner=="change"]
stopifnot(sprintf("%.4f",record$mean_added)=="0.0007")
y <- fread(file.path(out,"contact_distance.tsv"))
example <- y[scope=="training" & band=="2_4" & signal %in% c("A0_diff","A1_diff")]
stopifnot(identical(sprintf("%.3f",example$diff),c("0.376","0.350")))
write_comparisons(list(check_columns(x,gains,"directional gains",keys=c("scope","method","adjust","partner"),
                                     exact="n",tolerance=1e-10)),"29n07.tsv")
