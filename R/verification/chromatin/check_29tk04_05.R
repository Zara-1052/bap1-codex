source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_trimethyl/tables"
replay <- Sys.getenv("BAP1_TRI_REPLAY")
proof <- "verification/chromatin"
# Match every endpoint and the full fitted covariate roster.
# Use 1e-9 per probability and 1e-8 for library contrasts
# and intervals. Large effective sizes and separations get
# an extra 1e-10 relative tolerance. Decisions are exact.
all <- list()
for (stage in c("initial","all")) {
  path <- file.path(replay,stage)
  prior <- if (stage=="initial") reference else path
  prefix <- paste0("tri_within_",stage,"_")
  tag <- paste0("29tk04_",stage,"_")
  setting <- c("rule","baseline","adjust","profile")
  plan <- readRDS(file.path(out,paste0(prefix,"fits.rds")))
  captures <- record(path,"fit_indices.tsv")
  captures[,setting_id:=plan$specs[captures,on=setting,which=TRUE]]
  stopifnot(!anyNA(captures$setting_id),!anyDuplicated(captures,by=c(setting,"split")))
  checks <- list()
  for (i in seq_len(nrow(captures))) {
    key <- captures[i]
    fit <- plan$assignments[[key$split+1L]][[key$setting_id]]
    stem <- file.path(path,as.character(key$index))
    pos <- readBin(paste0(stem,".pair"),integer(),2L*key$n+1L,size=4L,endian="little")+1L
    mass <- readBin(paste0(stem,".mass"),numeric(),key$n+1L,endian="little")
    stopifnot(length(pos)==key$n*2L,length(mass)==key$n,all(pos==c(fit$h,fit$l)),
              identical(key$terms,paste(fit$terms,collapse=",")))
    checks[[i]] <- cbind(key,largest=max(abs(fit$mass-mass)))
  }
  checked <- rbindlist(checks)
  print(checked[,.(fits=.N,assignments=sum(n),max_weight_error=max(largest))])
  stopifnot(max(checked$largest)<1e-9)
  all[[stage]] <- checked
  keys <- list(support=c(setting,"split"),failed=setting,weights=c(setting,"id","block"),
       validation=c(setting,"subset","marker"),samples=c(setting,"subset","comparison","outcome","scale","sample"),
       effects=c(setting,"subset","comparison","outcome","scale"))
  for (field in names(keys)) {
    file <- paste0(prefix,field,if (field %in% c("weights","samples","support")) ".tsv.gz" else ".tsv")
    x <- new(file)
    y <- record(prior,file)
    numerical <- setdiff(names(y)[vapply(y,is.numeric,TRUE)],c("n","n_nearer","split","tie_high","tie_low","block"))
    cuts <- if (field=="weights") c("high","low") else intersect(numerical,c("estimate","low","high",
                                     "chr_low","chr_high","unpaired_low","unpaired_high"))
    compare_tables(paste0(tag,field),x,y,keys[[field]],numerical,if(field=="weights")1e-9 else 1e-8,1e-10,
          setNames(rep(list(0),length(cuts)),cuts))
  }
}
write_precise(rbindlist(all,idcol="stage"),file.path(proof,"29tk04_positions.tsv.gz"))

