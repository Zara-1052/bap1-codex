# Rscript verification/external/check_56ij.R
source("56_direction/matched_strands.R")
source("verification/external/direction_checks.R")
stages <- strsplit(Sys.getenv("BAP1_PAIR_STAGES","pilot,nano,WGBS,TAB"),",",fixed=TRUE)[[1]]
panel <- paired_panel()
tests <- list()
group <- c("stage","age","procedure","class_name","animal")
key <- c(group,"screen","arm","omit")
members <- c(group,"screen")
descriptive <- setdiff(support_fields,"effective")
# Matching decisions must be exact including cases omitted on one
# chromosome. Weighted sums over up to a million rows allow 1e-9
# absolute and 1e-11 relative for effective sizes. Predictors fixed
# by exact matching have zero difference up to accumulated roundoff.
differences <- list()
for (stage in stages) {
  label <- paste0("strand_",stage)
  source <- paste0("paired_",stage)
  ref <- file.path(direction_checks,source)
  path <- file.path(ref,"sites.tsv")
  if (file.size(path)<10) path <- file.path(paste0(ref,"_sites"),"sites.tsv")
  old <- read_tsv(path)
  inputs <- list()
  for (animal in unique(old$animal)) for (class_name in unique(old$class_name)) {
    fname <- paste0(stage,"_",animal,"_",class_name,".rds")
    file <- file.path(direction_tables,"matches",fname)
    if (!file.exists(file)) next
    d <- readRDS(file)
    for (procedure in names(d$methods)) {
      key_field <- d$methods[[procedure]]
      for (screen in d$screens) {
        gain <- panel_mask(panel,"gain",screen)[d$sites]
        loss <- panel_mask(panel,"loss",screen)[d$sites]
        i <- which(key_field$use & (gain | loss))
        sha <- direction_hash(d$sites[i]-1L,loss[i],d$flip[i],key_field$key[i],d$more[i],d$less[i],
                          !(d$more[i]|d$less[i]))
        inputs[[length(inputs)+1L]] <- data.frame(stage,age=d$age,animal,screen=as.integer(screen),
                        procedure,class_name,n=length(i),sha)
      }
    }
  }
  matched <- do.call(rbind,inputs)
  tests[[paste0(label,"_keys")]] <- compare_tables(matched,old,paste0(label," selected"),members)
  tests[[paste0(label,"_omissions")]] <- direction_file(paste0(label,"_omissions"),source,key,
                          1e-9,1e-11,descriptive)
  field <- c(descriptive,paste0(descriptive,"_min"),paste0(descriptive,"_max"),"scarce")
  tests[[label]] <- direction_file(label,source,c(group,"arm","metric"),1e-9,1e-11,field)
  name <- paste0(label,"_flags")
  if (nrow(read_tsv(file.path(original_direction,paste0(name,".tsv"))))>0)
     tests[[name]] <- direction_file(name,source,group)
  else stopifnot(nrow(read_tsv(file.path(direction_tables,paste0(name,".tsv"))))==0L)
  report <- read_tsv(file.path(direction_tables,paste0(label,".tsv.gz")))
  prior <- read_parquet(file.path(ref,paste0(label,".parquet")))
  index <- function(d) do.call(paste,d[c(group,"arm","metric")])
  j <- match(index(report),index(prior))
  for (column in c("value","lo","hi","screen_low","screen_high")) {
    i <- which(sign(report[[column]])!=sign(prior[[column]][j]))
    if (!length(i)) next
    differences[[length(differences)+1L]] <- data.frame(report[i,c(group,"arm","metric")],
                       column,current=report[[column]][i],previous=prior[[column]][j[i]])
  }
  cat(stage,nrow(matched),"selections,",nrow(report),"estimates\n")
}
suffix <- if (length(stages)==4L) "" else paste0("_",paste(stages,collapse="_"))
if (length(differences)) {
  changes <- do.call(rbind,differences)
  print(table(changes$metric,changes$column))
  write_precise(changes,file.path("verification/external",paste0("56ij_signs",suffix,".tsv.gz")))
  stopifnot(max(abs(changes$current),abs(changes$previous))<1e-9)
}
save_comparison(do.call(rbind,tests),file.path("verification/external",paste0("56ij",suffix,".tsv")))
