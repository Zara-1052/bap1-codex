# Rscript verification/external/check_58qrst.R
source("verification/external/strand_sensitivity.R")
source("58_evoc/specificity_inputs.R")
context <- readRDS(file.path(evoc_tables,"context.rds"))
archive <- read_parquet(file.path(review,"context.parquet"))
checks <- list()
# Require exact gene identities, assignments, counts, directions and
# sequences. Allow last-place rounding of normalized count inputs.
checks$context <- compare_tables(context,archive,"context","idx","control",1e-9,1e-12)
scores <- read_tsv(file.path(evoc_tables,"alternative_profiles.tsv"))
checks$profiles <- compare_tables(scores,file.path(review,"alternative_profiles.tsv"),"profile","code",
                      setdiff(names(scores),c("code","word","tet_core")),2e-12)
annotation <- file.path(raw,"annotation")
log <- readLines("../logs/evoc_context_part1.log")
stopifnot(any(grepl(digest::digest(file=file.path(annotation,"initial.py.source"),algo="sha256"),log,fixed=TRUE)),
          any(grepl("strand10",readLines(file.path(annotation,"failure.log")),fixed=TRUE)))
data <- specificity_data()
jobs <- chemical_assignments()
groups <- lapply(jobs,function(job) screen_sites(data$panel,job$screen))
direction <- readRDS(file.path(evoc_tables,"motif_directions.rds"))
match_key <- readRDS(file.path(evoc_tables,"matching_keys.rds"))
hash <- function(x) digest::digest(writeBin(as.integer(x),raw(),size=4L,endian="little"),
                                     algo="sha256",serialize=FALSE)
for (stage in c("slopes","sides","other")) {
  key <- c("group","method","screen","sex")
  name <- paste0("specific_",stage)
  checks[[name]] <- sensitivity_test(name,"specificity",c("group","method","coef","effect","field"),atol=1e-8)
  checks[[paste0(stage,"_support")]] <- sensitivity_test(paste0(name,"_support"),"specificity",key)
  fits <- readRDS(file.path(evoc_tables,paste0(name,"_fits.rds")))
  identities <- read_tsv(file.path(annotation,paste0(stage,"_identities.tsv")))
  moments <- read_npy(file.path(annotation,paste0(stage,"_moments.npy")))
  stopifnot(dim(moments)[1]==nrow(identities),identical(names(fits),names(jobs)))
  current <- array(NA_real_,dim(moments))
  for (i in seq_len(nrow(identities))) {
    r <- identities[i,]
    x <- fits[[paste0(r$screen,r$sex)]]$fits[[paste(r$group,r$method,r$coef)]]
    if (is.null(x)) {print(r);stop("Missing moment")}
    current[i,,,] <- array(x$values,c(20L,4L,4L))
  }
  checks[[paste0(stage,"_moments")]] <- compare_tables(data.frame(x=c(current)),data.frame(x=c(moments)),
                paste(stage,"all omission fits"),numeric_fields="x",atol=1e-8)
  ids <- read_tsv(file.path(annotation,paste0(stage,"_membership.tsv")))
  new <- do.call(rbind,lapply(fits,function(x) x$support[key]))
  new$sha <- vapply(seq_len(nrow(new)),function(i) {
    d <- new[i,]
    job <- paste0(d$screen,d$sex)
    base <- groups[[job]][[d$group]] & data$common>=1
    if (stage=="slopes") {
      scope <- sub("_(original|maintenance|OH|UM|other_A|cellular|both_external)$","",d$method)
      ix <- fits[[job]]$members[[paste(d$group,scope)]]
      return(hash(ix-1L))
    }
    if (stage=="sides") {
      s <- direction[[d$method]]
      ix <- which(base & s!=0)
      return(hash(rbind(ix-1L,s[ix])))
    }
    label <- sub("_(8gc|8|4)$","",d$method)
    score <- sub("^.*_","",d$method)
    s <- match_key$sign[[label]]
    ix <- which(base & s!=0)
    hash(rbind(ix-1L,s[ix],match_key$words[[score]][ix]))
  },"")
  checks[[paste0(stage,"_ids")]] <- compare_tables(new,ids,paste(stage,"signed strata"),key)
  cat(stage,nrow(new),"selections and",length(current),"numerical cells\n")
}
# The original model must also agree when read through the earlier
# all-pool estimates of 58e.
x <- read_tsv(file.path(evoc_tables,"specific_slopes.tsv.gz"))
a <- subset(x,method=="all_original" & coef=="A" & field=="T",select=c(group,effect,value,lo,hi))
x <- read_tsv(file.path(evoc_tables,"estimates.tsv.gz"))
b <- subset(x,group %in% unique(a$group) & rule=="all1" & term=="A" & field=="T",
                 select=c(group,contrast,value,lo,hi))
names(b)[2] <- "effect"
checks$original <- compare_tables(a,b,"58e",c("group","effect"),c("value","lo","hi"),1e-8)
save_comparison(do.call(rbind,checks),"verification/external/58qrst.tsv")
