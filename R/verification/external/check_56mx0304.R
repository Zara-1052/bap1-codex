# Rscript verification/external/check_56mx0304.R
source("56_mixtures/weight_changes.R")
source("verification/external/direction_checks.R")
# Ten significant digits in both the inputs and published estimates.
# Half a printed digit plus 1e-8 for means and 1e-7 for the solver,
# the source error criterion for equality and total variation.
keys <- list(profiles=c("population","method","feature","cell"),limits=c("population","method","feature"),
       inputs=c("method","feature"),bounds=weight_key,solutions=c(weight_key,"cell"))
checks <- list()
for (part in names(keys)) {
  name <- paste0("mixture_",part)
  absolute <- if (part %in% c("profiles","limits","inputs")) 1e-8 else 1e-7
  checks[[part]] <- direction_file(name,NULL,keys[[part]],absolute,5e-10,exact="can_fit",
     folder=mixture_folder)
}
read_comparison <- function(folder,name) read_tsv(file.path(folder,paste0("mixture_",name,".tsv.gz")))
weights <- read_comparison(mixture_folder,"solutions")
old <- read_comparison(original_direction,"solutions")
d <- dplyr::inner_join(weights,old,by=keys$solutions,suffix=c("_R","_archive"),relationship="one-to-one")
stopifnot(nrow(d)==nrow(old))
different <- sign(d$net_change_R)!=sign(d$net_change_archive)
write_precise(d[different,],"verification/external/56mx04_signs.tsv")
stopifnot(!any(different & pmax(abs(d$net_change_R),abs(d$net_change_archive))>1e-7))
bounds <- read_comparison(mixture_folder,"bounds")
solution <- dplyr::summarize(dplyr::group_by(weights,dplyr::across(dplyr::all_of(weight_key))),
            variation=sum(abs(net_change))/2,net=sum(net_change),.groups="drop")
test <- dplyr::left_join(bounds,solution,by=weight_key,relationship="one-to-one")
stopifnot(all(is.na(test$minimum)==is.na(test$variation)),
          all(test$can_fit==(!is.na(test$variation) & test$variation<=1+1e-7)),
          max(abs(test$net),na.rm=TRUE)<1e-7,max(abs(test$minimum-test$variation),na.rm=TRUE)<1e-7)
sensitivity <- read_tsv(file.path(mixture_folder,"precision_effects.tsv"))
cat("Signed weight changes",sum(different),"classification changes after removing text handoff",
    sum(sensitivity$compatibility_change),"availability",sum(sensitivity$availability_change),
    "max difference",max(abs(sensitivity$delta),na.rm=TRUE),"\n")
save_comparison(do.call(rbind,checks),"verification/external/56mx0304.tsv")
