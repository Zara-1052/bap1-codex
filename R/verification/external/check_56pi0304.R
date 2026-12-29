# Rscript verification/external/check_56pi0304.R
source("56_pilot/pilot_contrasts.R")
source("verification/external/direction_checks.R")
# The reporting code receives only chromosome sums. Use the original
# 1e-7 direct fit check for individual normal equations, and a tighter
# 1e-8 tolerance on estimates, subtraction and jackknife limits.
reference <- "pilot_report"
keys <- c("mode","group","comparison")
base <- c(keys,"result","metric","response")
mice <- c(keys,"sample","screen","metric","response")
counts <- paste0("n_",pilot_ids)
checks <- list()
checks$small <- direction_file("pilot_limits",reference,c("mode","group","class_name"),folder=pilot_folder)
changes <- list()
for (name in c("pilot_mice","pilot_effects","pilot_genotypes")) {
  by <- if (name=="pilot_mice") mice else base
  checks[[name]] <- direction_file(name,reference,by,1e-8,0,
          c(counts,"n","higher","lower","tied","plus","adult_holdout"),folder=pilot_folder)
  previous <- read_parquet(file.path(direction_checks,reference,paste0(name,".parquet")))
  current <- read_tsv(file.path(pilot_folder,paste0(name,".tsv.gz")))
  key <- function(x) do.call(paste,x[by])
  k <- match(key(current),key(previous))
  stopifnot(!anyNA(k))
  for (field in intersect(c("value","lo","hi","split_low","split_high","pair1","pair2"),names(previous))) {
    i <- which(sign(current[[field]])!=sign(previous[[field]][k]))
    if (!length(i)) next
    changes[[length(changes)+1L]] <- data.frame(table=name,current[i,by],field,
                           actual=current[[field]][i],expected=previous[[field]][k[i]])
  }
}
if (length(changes)) {
  changed <- dplyr::bind_rows(changes)
  print(table(changed$response,changed$field))
  write_precise(changed,"verification/external/56pi04_signs.tsv.gz")
  stopifnot(max(abs(changed$actual),abs(changed$expected))<1e-8)
}
# Reproduce the earlier failure on the first unshared threshold, then
# verify all actual overlaps without borrowing an unreported threshold.
archived <- read_tsv(file.path(original_direction,"strand_pilot.tsv.gz"))
prior <- subset(archived,metric=="gap" & procedure=="raw" & arm %in% c("gain","loss"))
prior$identity <- paste(prior$animal,prior$class_name,prior$arm)
now <- read_tsv(file.path(pilot_folder,"pilot_mice.tsv.gz"))
own <- subset(now,mode=="both_strands" & group %in% c("gain","loss") & metric=="gap" & response=="pilot")
direct <- tapply(own$value,paste(own$sample,own$comparison,own$group),mean)
absent <- prior[!prior$identity %in% names(direct),]
initial <- readLines(file.path(direction_checks,"pilot_initial/stopped.txt"),warn=FALSE)
stopifnot(absent$identity[1]=="ctrl_3139 both_2 gain",
          identical(initial,"('ctrl_3139', 'both_2', 'gain')"))
original <- read_tsv("56_pilot/historical/unavailable_thresholds.tsv")
stopifnot(setequal(absent$identity,paste(original$sample,original$comparison,original$group)))
shared <- prior[prior$identity %in% names(direct),]
stopifnot(nrow(shared)==40,setequal(shared$class_name,pilot_signals[-1]))
checks$historical <- compare_tables(data.frame(id=shared$identity,value=as.numeric(direct[shared$identity])),
       data.frame(id=shared$identity,value=shared$value),"joint direct gap checks","id","value",1e-7)
for (file in c("pilot_limits.tsv","pilot_effects.tsv.gz","pilot_genotypes.tsv.gz","pilot_mice.tsv.gz")) {
  # Both historical attempts exported all estimates before checking
  # the overlap. The error concerned the extra diagnostic labels.
  payload <- function(folder) {
    path <- file.path(direction_checks,folder,file)
    h <- if (endsWith(file,"gz")) gzfile(path,"rb") else base::file(path,"rb")
    on.exit(close(h))
    readBin(h,what="raw",n=100000000L)
  }
  stopifnot(identical(payload("pilot_initial"),payload("pilot_report")))
}
cat(nrow(absent),"unshared thresholds and",nrow(shared),"common checks confirmed\n")
save_comparison(do.call(rbind,checks),"verification/external/56pi0304.tsv")
