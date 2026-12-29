# Rscript verification/contacts/check_89l.R from research/R
# Compare the exact displayed precision in both historical notes.
# Link the original two decimal corrections to the complete held-out
# predictions, independently of endpoint-conditioned model estimates.
source("verification/contacts/compare.R")
native <- "verification/contacts/iterations/89/first"
tables <- "89_kinetics/tables"
read <- function(name) fread(file.path(tables,name))
reported <- read("reported_groups.tsv")
timing <- read("timing_choices.tsv")
models <- read("comparison.tsv.gz")
exact <- read("exact_example.tsv")
flow <- read("return_flow.tsv")
limits <- read("measurement_limits.tsv")
loss <- models[direction=="loss" & selection=="at_least_20" & version=="raw"]
gain <- models[direction=="gain" & selection=="at_least_20" & version=="raw"]
selected <- flow[direction=="loss" & selection=="at_least_20" & unmeasured %in% c(0,.1,.25,.5)]
exact_loss <- exact[direction=="loss"]
matrix_error <- fread("89_kinetics/historical/triangular.tsv")[path=="loss",maximum_error]
stopifnot(gain$at74_sum_err>4,
          read("heldout.tsv")[direction=="gain" & trained=="loss" & metric=="t" &
                              selection=="at_least_20",error]>4,
          limits[type=="unknown allocation",max_abs_change]<.01,
          models[version=="raw" & selection=="atac_loss",total_normal<0 & total_mutant>0 &
                 status=="mutant total unreached"])
values <- list(
  "4"=c(loss$h_linear,loss$h_obs,loss$h_pred),
  "14"=c(loss$n_min,loss$n_max,gain$n_min,gain$n_max),
  "16"=c(loss$amount_h,loss$composition_h,loss$adult_H),
  "22"=c(loss$first,loss$second,loss$progress,loss$h_pred,loss$h_obs),
  "23"=loss$h_resid_linear,
  "24"=c(gain$progress,gain$h_error),
  "25"=c(selected$unmeasured[-1],selected$h_min),
  "26"=c(exact_loss$formation,exact_loss$first_oxidation,exact_loss$further_oxidation,
         exact_loss$t_min,exact[direction=="gain",t_min]),
  "42"=c(reported$H_linear[1],reported$H_steps[1],loss$h_linear,loss$h_pred,
         reported$H_min[1],reported$H_max[1],reported$H_min[2],reported$H_max[2],
         models[version=="raw" & direction=="loss" & selection=="ac_down",h_error]),
  "44"=c(loss$h_error,.01,limits[type=="assay transfer",low],limits[type=="assay transfer",high]),
  "62"=matrix_error)
for(i in 1:5) values[[as.character(35+i)]] <- unlist(reported[i,.(H_adult,H_linear,H_steps,T_adult,T_steps)])

extract <- function(version) {
  text <- readLines(file.path(native,paste0(version,".txt")))
  lines <- gsub("−","-",gsub("\\]\\([^)]*\\)","]",text))
  lines <- gsub("1[.]18[.]1","",lines)
  result <- lapply(names(values),function(k) {
    line <- lines[as.integer(k)]
    printed <- regmatches(line,gregexpr("[+-]?[0-9]+[.][0-9]+|[0-9]+,[0-9]{3}",line,perl=TRUE))[[1]]
    observed <- values[[k]]
    if (k=="42" && version=="earlier") observed <- observed[-(1:4)]
    if(length(printed)!=length(observed)) stop(k," ",line)
    digits <- ifelse(grepl(",",printed),0L,nchar(sub("^.*[.]","",printed)))
    shown <- mapply(function(y,d) sprintf("%.*f",d,y),observed,digits)
    data.table(version,line=as.integer(k),position=seq_along(printed),printed,calculated=observed,shown,
               match=as.numeric(gsub(",","",printed))==as.numeric(shown))
  })
  rbindlist(result)
}
both <- rbind(extract("earlier"),extract("release"))
setorder(both,version,line,position)
write_precise(both,"verification/contacts/89l_claims.tsv")
errors <- both[match==FALSE]
print(errors)
stopifnot(nrow(errors)==2,all(errors$version=="earlier"),all(errors$line==c(36,37)),
          all(errors$position==c(2,4)))
study <- "../investigations/kinetics"
copies <- c("../notebook/Sources/05 - Investigations/Kinetics/Study - Kinetics - Overview.md",
            "../notebook/History/05 - Investigations/Kinetics/Study - Kinetics - Predictions.md")
hash <- function(file) digest::digest(file=file,algo="sha256")
for(i in 1:2) stopifnot(hash(copies[i])==hash(file.path(study,c("README.md","predictions.md")[i])))

# The two example logs retained six printed fields per row. Only
# five numerical entries were visible around pandas' ellipsis.
replay <- fread(file.path(native,"exact_example.tsv"))
for (ver in c("example","labels")) {
  log <- readLines(paste0("../logs/kinetics_",ver,".log"))
  for (dir_label in c("gain","loss")) {
    line <- grep(paste0("^[01] +",dir_label),log,value=TRUE)
    printed <- as.numeric(regmatches(line,gregexpr("-?[0-9]+[.][0-9]+(?:e[+-][0-9]+)?",
                                      line,perl=TRUE))[[1]])
    subset <- replay[direction==dir_label]
    numeric <- unlist(subset[,.(selected_rate,first_oxidation,formation,t_min)])
    stopifnot(length(printed)==5,all(round(numeric,6)==printed[1:4]),
              signif(subset$h_miss_low,7)==printed[5])
  }
}
summary <- both[,.(checked=.N,matched=sum(match),different=sum(!match)),by=version]
print(summary)
write_precise(summary,"verification/contacts/89l.tsv")
