# Rscript verification/external/check_56pi11.R
source("verification/external/direction_checks.R")
folder <- "56_pilot/figures"
# Original plots read the ten-significant-digit source twice. Allow
# half a last digit plus 1e-9 for the mean of two rounded estimates.
keys <- c("mode","group","metric","response")
checks <- list()
checks$mice <- direction_file("figure_pilot_samples",NULL,"sample",1e-9,5e-10,c("n","max_n","screens"),
                              "value",folder)
checks$slopes <- direction_file("figure_pilot_sources",NULL,keys,1e-9,5e-10,
            paste0("n_",pilot_ids),c("value","lo","hi"),folder)
raw <- read_tsv(file.path(original_direction,"figure_pilot_sources.tsv"))
get <- function(panel) read_tsv(file.path(folder,paste0(panel,"_positions.tsv")))
mice <- get("mouse")
stopifnot(identical(mice$sample,c("ctrl_3139","mut_3391","ctrl_3200","mut_3201")),
          all(mice$x==c(0,.58,1.56,2.14)),all(as.numeric(mice$text)==round(mice$value,2L)),
          all(mice$label==paste0(sub(".*_","",mice$sample),"\n",format(mice$n,big.mark=",",trim=TRUE))))
region <- get("regional")
shift <- get("shift")
coverage <- get("transfer")
stopifnot(nrow(region)==8,nrow(shift)==8,nrow(coverage)==4,
      all(region$y==match(region$group,c("all","stable","gain","loss"))-1+ifelse(region$mode=="both_strands",-.125,.125)),
      all(shift$y==match(shift$mode,c("both_strands","one_each","paired_normal","single_adjusted"))-1+
                          ifelse(shift$metric=="A",-.13,.13)),
      all(coverage$y==0:3),all(coverage$text==sub("-","−",sprintf("%+.2f",coverage$value),fixed=TRUE)))
for (d in list(region,shift,coverage)) {
  joined <- dplyr::inner_join(d,raw,by=keys,relationship="one-to-one")
  stopifnot(nrow(joined)==nrow(d))
  for (field in c("lo","value","hi"))
    stopifnot(max(abs(joined[[paste0(field,".x")]]-joined[[paste0(field,".y")]]))<1e-8)
}
stopifnot(any(grepl("^Pages: +1$",system2("pdfinfo",file.path(folder,"pilot.pdf"),stdout=TRUE))))
cat("Confirmed four mouse levels, counts, all source estimates, 20 displayed comparisons, labels and axes\n")
save_comparison(do.call(rbind,checks),"verification/external/56pi11.tsv")
