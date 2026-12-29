# 29_contacts/section_29n07_contact_increment.R
# Does greater agreement with the preferred side yield more accurate held-out predictions?
# Unit    an adjusted Q² difference on identical sites or a standardized covariance contrast
# Inputs  29n05 chromosome intervals and 29n06 leave-one-chromosome-out forecasts
# Outputs 29_contacts/tables/ contact_increment.tsv, contact_distance.tsv and contact_precision.tsv
# Working directory research/R
# Rscript 29_contacts/section_29n07_contact_increment.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_contacts/tables"
sets <- c("training","holdout","all")
model <- rbindlist(setNames(lapply(sets,function(label)
      fread(file.path(out,paste0("contact_models_",label,".tsv")))),sets),idcol="scope")
covariance <- rbindlist(setNames(lapply(sets,function(label)
      fread(file.path(out,paste0("contact_covariance_",label,".tsv")))),sets),idcol="scope")

# 29n07.1  Hold the neighborhood constant while adding contact direction ----
# Compare the model including the true left–right preference against
# the symmetric model. A positive difference means smaller squared error.
# The two folds exchange H3K27me3 library halves. Report each and
# average them without implying two independent animal cohorts.
stopifnot(!anyDuplicated(model,by=c("scope","method","fold","adjust","partner","model")))
per_half <- dcast(model,scope+method+fold+adjust+partner+n~model,value.var="q2")
stopifnot(!anyNA(per_half))
per_half[,added:=observed-linear]
per_half[,displaced_added:=displace-linear]
per_half[,remote_added:=remote-linear]
increment <- per_half[,.(n=n[1],first=added[fold==0L],second=added[fold==1L],mean_added=mean(added),
          displaced=mean(displaced_added),remote=mean(remote_added)),by=.(scope,method,adjust,partner)]
print(increment[method=="P13_ice_ctrl" & adjust=="full" & partner %in% c("prior","change")])
write_precise(increment,file.path(out,"contact_increment.tsv"))

# 29n07.2  Keep the two types of evidence separate ----
# Agreement with a partner uses only strong, replicated contacts at
# that distance. Prediction uses all focal bins with support in all
# distance bands. Their denominators are different.
near <- covariance[method=="P13_ice_ctrl" & category=="all" &
               signal %in% c("A0_diff","A1_diff","P_wt")]
near[,minimum_kb:=as.integer(sub("_.*","",band))*25L]
near[,maximum_kb:=as.integer(sub(".*_","",band))*25L]
setorder(near,scope,minimum_kb,signal)
print(near[scope=="holdout",.(minimum_kb,maximum_kb,signal,n,n_pairs,diff,low,high)])
write_precise(near,file.path(out,"contact_distance.tsv"))
# A precision sensitivity for the normalizing SST, leaving predictions
# fixed. The historical model table retains its original arithmetic.
precision <- model[,.(scope,method,fold,adjust,partner,model,q2,q2_double,
                      rounding=q2_double-q2,different_sign=sign(q2)!=sign(q2_double))]
print(precision[,.(n=.N,largest=max(abs(rounding)),directions=sum(different_sign)),by=scope])
write_precise(precision,file.path(out,"contact_precision.tsv"))
cat("Saved directional increments and measured distance effects in",out,"\n")
