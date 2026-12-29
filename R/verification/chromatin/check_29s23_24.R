source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
source("verification/chromatin/compare_29s.R")
zones <- c("inner","near","outer")
groups <- c("complete","nonoverlap","within_gene")
for (kind in c("plot","raw")) {
  signal <- if (kind=="plot") "plot" else "map30"
  prefix <- paste0("timing_",kind,"_")
  id <- paste0("29s23_",kind,"_")
  library <- old(paste0(prefix,"libraries.tsv.gz"))[population=="primary" & rule=="base" & mode==signal &
          region=="local" & summary=="ratio"]
  center <- old(paste0(prefix,"effects.tsv.gz"))[population=="primary" & rule=="base" & mode==signal &
          region=="local" & summary=="ratio"]
  sides <- old(paste0("side_",kind,"_inference.tsv.gz"))[mode==signal & driver=="k36me2" &
            model=="local" & frac==.25 & measure=="ratio"]
  library[,included:=TRUE]
  library[,x:=c(0,1,2.45,3.45)[match(paste(stage,condition),c("P12 ctrl","P12 mut","adult ctrl","adult mut"))]+
           c(-.145,-.145/3,.145/3,.145)[rep]]
  compare_tables(paste0(id,"libraries"),new(paste0(prefix,"libraries.tsv")),library,c("stage","condition","rep"),
      c("upper","lower","contrast","x"),atol=2e-10)
  changes <- data.table(stage=c("P12","adult"),y=c(center$early,center$adult),x=c(.5,2.95))
  compare_tables(paste0(id,"changes"),new(paste0(prefix,"changes.tsv")),changes,"stage","y",atol=2e-10)
  grid <- sides[scope=="complete" & where %in% zones,.(region,where,adult)]
  grid[,x:=match(where,zones)]
  grid[,y:=match(region,rev(zones))]
  grid[,bound:=max(.6,abs(min(adult))*1.05)]
  grid[,label:=sprintf("%+.2f",adult)]
  grid[,light:=adult < -.65*bound]
  grid[,same:=x+y==4L]
  compare_tables(paste0(id,"matrix"),new(paste0(prefix,"heat.tsv"),chars="label"),grid,c("region","where"),
      c("adult","bound"),atol=2e-10)
  refit <- sides[scope %in% groups & where==region]
  expected <- refit[,.(scope,region,interaction,low,high,
       y=c(2L,1L,0L)[match(region,zones)]+c(.18,0,-.18)[match(scope,groups)])]
  compare_tables(paste0(id,"interaction"),new(paste0(prefix,"interactions.tsv")),expected,c("scope","region"),
         c("interaction","low","high"),atol=2e-10)
  rows <- rbind(center,refit[scope=="complete"],fill=TRUE)
  early <- rows[,.(region,stage="early",effect=early,low=early_low,high=early_high)]
  adult <- rows[,.(region,stage="adult",effect=adult,low=adult_low,high=adult_high)]
  expected <- rbind(early,adult)
  expected[,x:=match(region,c("local",zones))-1L+.27*((stage=="adult")-.5)]
  compare_tables(paste0(id,"effects"),new(paste0(prefix,"effects.tsv")),expected,c("region","stage"),
            c("effect","low","high","x"),atol=2e-10)
  path <- file.path("29_sides/figures",paste0("timing_",kind))
  stopifnot(file.size(paste0(path,".pdf"))>10000,file.size(paste0(path,".png"))>50000)
  cat("Verified 44 figure records in",path,"\n")
}
