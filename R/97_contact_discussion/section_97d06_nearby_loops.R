# 97_contact_discussion/section_97d06_nearby_loops.R
# Can short loop gains coexist with weaker distant contacts?
# Slide 11 and HTML 26. Units are eligible loops and projected 25 kb pairs.
# Inputs from 39j1–2 include both the historical boundary rule and the
# corrected BED rule, plus balanced contact totals in adult maps.
# Outputs in 97_contact_discussion/tables are strong_loops.tsv,
# loop_shares.tsv, early_pairs.tsv and short_effects.tsv.
# Working directory is research/R
# Rscript 97_contact_discussion/section_97d06_nearby_loops.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
input <- "39_contact_reviews/tables"
versions <- c(lab=input,bed=file.path(input,"loop_bed"))
tables <- "97_contact_discussion/tables"
hubs <- fread(file.path(tables,"strong_windows.tsv"))
key <- c("chrom","left","right")

# 1. Reverse the denominator explicitly. The first fraction starts
# with all eligible adult gains labeled Polycomb at both arms. The
# second starts with all eligible loops joining two very strong windows.
adult_loops <- function(folder) {
  pc <- fread(file.path(folder,"adult_pc_loops.tsv.gz"))
  x <- pc[eligible_bases==TRUE]
  ids <- paste(hubs$chrom,hubs$start)
  x[,strong_left:=paste(chrom,left*25000L) %in% ids]
  x[,strong_right:=paste(chrom,right*25000L) %in% ids]
  x[,both:=strong_left & strong_right]
  x[,gain:=direction=="up_in_mutant"]
  x[,near:=separation>=4 & separation<40]
  stopifnot(all(x$near==x$short))
  x[,.(loop_id,chrom,start1,end1,start2,end2,left,right,near,both,gain)]
}
adult <- rbindlist(lapply(versions,adult_loops),idcol="version")
print(adult[version=="lab" & both,.(loop_id,chrom,start1,start2,near,gain)])
ratios <- adult[,.(eligible=.N,stronger=sum(gain),both_top=sum(both),
  both_stronger=sum(both & gain),short_gains=sum(near & both & gain),
  both_given_gain=mean(both[gain]),gain_given_both=mean(gain[both])),by=version]
print(ratios)
write_precise(adult,file.path(tables,"strong_loops.tsv"))
write_precise(ratios,file.path(tables,"loop_shares.tsv"))

# 2. A different comparison selects P13 loops without regard to gain
# and tests the adult signal. Distinct native loops can collapse onto
# a common projected pixel. Keep the unique pairs in each version.
early_pairs <- function(folder) {
  pc <- fread(file.path(folder,"P13_pc_loops.tsv.gz"))
  x <- pc[eligible_bases & short]
  x[,.(native_loops=.N,ids=paste(loop_id,collapse=",")),by=key]
}
nominations <- rbindlist(lapply(versions,early_pairs),idcol="version")
print(nominations[,.(pairs=.N,native=sum(native_loops)),by=version])
issued <- nominations[version=="lab"]
corrected <- nominations[version=="bed"]
print(head(corrected[!issued,on=key]))
write_precise(nominations,file.path(tables,"early_pairs.tsv"))

# 3. The uniform expectation matches distance. The conditional one
# also preserves each end's nearby contact total. Compare the change
# in the two log ratios at the same nominated pixels in each library.
short_effects <- function(folder) {
  blocks <- fread(file.path(folder,"loop_blocks.tsv.gz"))
  choose <- blocks[startsWith(sample,"adult_") & selection=="P13" &
                     scheme=="balanced" & panel=="both_PC"]
  libs <- choose[,.(pairs=sum(n_pairs),O=sum(observed),U=sum(uniform),M=sum(conditional)),by=sample]
  libs[,mutant:=grepl("_mut_",sample)]
  libs[,enrichment:=log2(O/U)]
  libs[,margins:=log2(M/U)]
  libs[,preference:=log2(O/M)]
  stopifnot(nrow(libs)==6L,max(abs(libs$enrichment-libs$margins-libs$preference))<1e-12)
  values <- melt(libs,id.vars=c("sample","mutant","pairs"),
                 measure.vars=c("enrichment","margins","preference"),variable.name="metric",
                 variable.factor=FALSE)
  values[,{
    test <- t.test(value[mutant],value[!mutant])
    delta <- mean(value[mutant])-mean(value[!mutant])
    interval <- 100*(2^test$conf.int-1)
    list(pairs=unique(pairs),delta_log2=delta,pct=100*(2^delta-1),
         pct_lo=interval[1],pct_hi=interval[2])
  },by=metric]
}
effects <- rbindlist(lapply(versions,short_effects),idcol="version")
stopifnot(all(effects$pairs==nominations[, .N,by=version]$N[match(effects$version,names(versions))]))
print(effects)
write_precise(effects,file.path(tables,"short_effects.tsv"))
cat("Saved the two denominators and both sets of nominated short pairs in",tables,"\n")
