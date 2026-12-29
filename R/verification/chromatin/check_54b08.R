source("verification/chromatin/compare_printed.R")
source("shared/precision.R")
study <- "../reviews/strand_biology"
tables <- "54_biochemical_review/tables"
checks <- "verification/chromatin/fields"
read_tsv <- function(path, name, classes=NA) {
  f <- file.path(path,name)
  as.data.table(read.delim(f,check.names=FALSE,na.strings=c("NA",""),colClasses=classes))
}
prior <- function(name,...) read_tsv(study,name,...)
fresh <- function(name,...) read_tsv(tables,name,...)

source("shared/formats.R")
path <- "verification/external/iterations/58/rates"
read_mat <- function(name) as.data.table(read_parquet(file.path(path,paste0(name,".parquet"))))
s <- fresh("adult_support.tsv")
s[,screen:=as.character(screen)]
raw_support <- read_mat("rates_support")
raw_support <- raw_support[group %in% s$group & rule %in% s$rule & method=="strong",
                           names(s),with=FALSE]
compare_tables("54b08_screens",s,raw_support,c("group","rule","screen","sex"))

# Original screen-by-screen and omission-specific effects were calculated
# on the same ZIP. Compare direct genotype terms. The R reader began at
# the strand levels. Inherit 58g's 1e-9 point allowance after summing.
a <- fresh("chemistry_by_assignment.tsv")
original <- read_mat("omitted")[group %in% s$group & rule %in% s$rule &
        method=="strong" & effect=="adult",
        .(id=paste0(screen,sex),rule,group,omission=ifelse(omit==0,"full",paste0("chr",omit)),
          chemical,change_pp=gap)]
key <- c("id","rule","omission","chemical")
diff <- merge(original[group=="gain_KR"],original[group=="gain_Aclow"],by=key)
diff <- diff[,.(id,rule,group="gain_KR_minus_gain_Aclow",omission,chemical,
                change_pp=change_pp.x-change_pp.y)]
compare_tables("54b08_assignment_omissions",a,rbind(original,diff),c(key,"group"),"change_pp",
               1e-9,thresholds=list(change_pp=0))
b <- fresh("adult_contrasts.tsv")
actual <- read_mat("rates")[group %in% b$group & rule %in% b$rule & method=="strong" &
         effect=="adult" & side=="gap",.(group,rule,chemical,value,lo,hi)]
compare_tables("54b08_contrasts",b[,names(actual),with=FALSE],actual,c("group","rule","chemical"),
               c("value","lo","hi"),1e-9,thresholds=list(value=0,lo=0,hi=0))
em <- "../investigations/em_strands/results"
measured <- fresh("adult_em.tsv")
strands <- read_tsv(em,"figure_strands.tsv")[measure %in% measured$measure &
           group %in% measured$group,.(group,measure,estimate,min_n,max_n,M1,M2,F1,F2)]
continuous <- read_tsv(em,"figure_coefficients.tsv")[group=="gain" &
       effect=="mut_minus_ctrl",.(group,measure="DNMT3A slope change",estimate=value,min_n,max_n,M1,M2,F1,F2)]
compare_tables("54b08_em",measured[,names(strands),with=FALSE],rbind(strands,continuous),
               c("group","measure"),c("estimate","M1","M2","F1","F2"),1e-9)

# Displayed comparison and six uncertainty statements in the written review.
source_text <- readLines(file.path(study,"tests.md"))
parts <- strsplit(grep("^[|] (Normal gain|Higher H3K4me3|Lower H3K27ac|Second row)",source_text,value=TRUE),
                  "|",fixed=TRUE)
arms <- c("gain","gain_KR","gain_Aclow","gain_KR_minus_gain_Aclow")
stopifnot(length(parts)==4L)
shown <- rbindlist(lapply(seq_along(parts),function(i) {
  tokens <- trimws(parts[[i]])
  x <- b[group==arms[i] & rule=="all1" & chemical %in% c("T","M","H")]
  if (i<4L) {
    support <- s[group==arms[i] & rule=="all1",range(sites)]
    stopifnot(identical(as.integer(strsplit(gsub(",","",tokens[3]),"–")[[1]]),support))
  }
  data.table(group=arms[i],chemical=c("T","M","H"),
             printed=as.numeric(chartr("−","-",tokens[4:6])),
             regenerated=round(x$value[match(c("T","M","H"),x$chemical)],3))
}))
stopifnot(all(shown$printed==shown$regenerated))
print(shown)
cases <- data.table(group=arms[c(1,1,4,4,4,3)],rule=c("all1","joint1",rep("all1",4)),
        chemical=c("M_minus_halfT","evoC_minus_EM","H","M","M_minus_halfT","H"))
text <- gsub("[ +]","",chartr("−","-",paste(source_text,collapse=" ")))
intervals <- b[cases,on=.(group,rule,chemical)]
intervals[,display:=sprintf("[%.3f,%.3f]",lo,hi)]
stopifnot(all(vapply(intervals$display,grepl,TRUE,x=text,fixed=TRUE)))
print(intervals)
write_precise(shown,file.path(checks,"54b08_printed_points.tsv"))
write_precise(intervals,file.path(checks,"54b08_printed_intervals.tsv"))
