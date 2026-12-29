# Rscript verification/rna/check_94c22_text.R from research/R.
# Match displayed numbers with fresh, unrounded entries. The evidence file
# retains last-place disagreements instead of changing the tolerance.
source("verification/rna/chip_checks.R")
first <- readLines(file.path(study,"README.md"))
second <- readLines(file.path(study,"verify/README.md"))
paper <- readLines(file.path(repos,"astra-sources/research/bap1-paper.md"),warn=FALSE)
stopifnot(grepl("1D",paper[120]),grepl("2D and S3D",paper[136]),grepl("3C",paper[144]),
          grepl("6% less",paper[156]),grepl("summits=200",paper[493]),grepl("ChIPseeker",paper[495]))
numbers <- function(s) {
  s <- gsub("−","-",gsub("(?<=[0-9]),(?=[0-9]{3})","",s,perl=TRUE),fixed=TRUE)
  regmatches(s,gregexpr("[-+]?[0-9]+([.][0-9]+)?",s))[[1]]
}
body <- function(line,doc=first) {
  # Drop the table label column, including panel numbers and TSS widths.
  x <- gsub("\\|","/",doc[line],fixed=TRUE)
  cells <- strsplit(x,"|",fixed=TRUE)[[1]]
  if (identical(doc,second)) cells[3] else paste(cells[-(1:2)],collapse=" ")
}
check <- function(line,values,source="review",field=NULL,excerpt=NULL,places=NULL) {
  doc <- if (source=="review") first else second
  content <- if (!is.null(excerpt)) excerpt else body(line,doc)
  shown <- numbers(content)
  if (!is.null(field)) shown <- shown[field]
  if (length(shown)!=length(values) || anyNA(shown) || anyNA(values)) {
    print(list(line=line,text=content,expected=shown,values=values))
    stop("Check field mapping")
  }
  digits <- if (is.null(places)) ifelse(grepl("[.]",shown),nchar(sub("^.*[.]","",shown)),0L) else places
  value <- as.numeric(values)
  printed <- as.numeric(shown)
  limit <- ifelse(digits==0,0,0.5*10^(-digits))
  pass <- abs(value-printed)<=limit
  data.frame(source,line,entry=seq_along(value),shown=shown,unrounded=value,
     direct=sprintf("%.*f",as.integer(digits),value),difference=value-printed,limit,pass)
}
interval <- function(x,field,scale=100) {
  cols <- paste0(field,c("","_lo","_hi"))
  scale*as.numeric(x[cols])
}
values <- function(x) as.numeric(x[c("est","lo","hi")])
audit <- list()
add <- function(x) audit[[length(audit)+1L]] <<- x
manifest <- subset(read_summary("inputs_inventory.tsv"),set=="B_workbook")
for (j in seq_len(nrow(manifest)))
  add(check(49+j,as.numeric(manifest[j,c("rows","fdr_up","fdr_down")])))
x <- subset(read_summary("contrasts.tsv.gz"),bins=="coarse" & chromset=="chr1-19,X")
get_row <- function(id,feature="Promoter",shape="lab_summit",window=1000,generation="B") {
  d <- subset(x,label==id & category==feature & geometry==shape & gen==generation & tss==window)
  stopifnot(nrow(d)==1L)
  d
}
ub <- "adult_H2AK119ub"
atac <- "adult_ATAC"
ac <- "adult_H3K27ac"
ac0 <- "P12_H3K27ac"
me <- "adult_H3K27me3"
me0 <- "P12_H3K27me3"
distal <- "Downstream/Intergenic"
cats <- c("Promoter","Exon/UTR","Intron",distal)
for (j in seq_along(cats)) {
  d <- get_row(ub,cats[j])
  add(check(98+j,c(d$k_up,100*d$share_up,d$k_down,100*d$share_down,d$k_inv,100*d$share_inv,
       interval(d,"down_minus_inv"),interval(d,"up_minus_inv"))))
}
rows <- list(get_row(ub),get_row(ub,shape="midpoint401"),get_row(ub,shape="fullpeak"),
    get_row(ub,window=3000),get_row("adult_H2AK119ub_v2",shape="window401",generation="A"),
    get_row("adult_H2AK119ub_v3",shape="window401",generation="A"))
for (j in seq_along(rows)) {
  z <- interval(rows[[j]],"logOR_down_in_cat",1)
  add(check(124+j,if (j==4L) z[1] else z))
}
for (j in seq_along(labs <- c(ub,ac,ac0,me0,me,atac))) {
  z <- unlist(lapply(c("Promoter","Intron",distal),function(f) {
    d <- get_row(labs[j],f,"fullpeak")
    100*c(d$share_up,d$share_down,d$share_inv)
  }))
  add(check(207+j,z))
}
for (j in seq_along(names <- c("Promoter","Intron",distal))) {
  d <- get_row(atac,names[j])
  add(check(185+j,c(100*c(d$share_up,d$share_down,d$share_inv),
         interval(d,"up_minus_inv"),interval(d,"down_minus_inv"))))
}
adult <- unlist(lapply(names,function(f) interval(get_row(me,f),"down_minus_inv")))
older <- vapply(names,function(f) 100*get_row(me,f,"window401",generation="A")$down_minus_inv,numeric(1))
add(check(160,adult))
add(check(161,older))
tv <- subset(read_summary("tv_distance.tsv"),geometry=="lab_summit" & b=="invariant")
age <- subset(read_summary("h3k27me3_cross_age.tsv"),geometry=="lab_summit" & tss==1000)
for (j in 1:2) {
  z <- unlist(lapply(c(me,me0),function(id)
    as.numeric(subset(tv,label==id & a==c("down","up")[j])[c("TV","lo","hi")])))
  add(check(166+j,z))
  y <- unlist(lapply(c("Promoter",distal,"Intron"),function(f)
    100*as.numeric(subset(age,category==f & stat==c("share_up","share_down")[j])[c("adult_minus_p12","lo","hi")])))
  add(check(175+j,y))
}
s <- function(line,values,from=1L) {
  add(check(line,values,field=seq(from,length.out=length(values)),excerpt=first[line]))
}
d <- get_row(ub)
s(107,100*c(d$p_down_given_cat,d$p_up_given_cat,d$n_down/sum(d$n_up,d$n_down,d$n_inv),
            d$n_up/sum(d$n_up,d$n_down,d$n_inv)))
s(108,c(exp(d$logOR_down_in_cat),interval(d,"logOR_down_in_cat",1)))
s(112,interval(rows[[2]],"down_minus_inv"))
gen <- subset(read_summary("gencode_vM25_check.tsv"),gen=="B" & flag=="tss1kb")
s(113,interval(subset(gen,label==ub),"down_minus_invariant"),2)
s(114,interval(rows[[4]],"down_minus_inv"),2)
s(115,interval(rows[[3]],"down_minus_inv"))
d <- rows[[5]]
s(117,c(100*c(d$share_down,d$share_inv),interval(d,"down_minus_inv"),d$k_up,d$k_down),2)
d <- get_row(ac,distal)
s(137,c(100*c(d$share_down,d$share_up,d$share_inv),interval(d,"down_minus_inv"),100*d$p_down_given_cat))
for (j in 1:2) {
  d <- get_row(ac,c("Promoter","Intron")[j])
  s(137+j,100*if (j==1L) c(d$share_up,d$share_inv,d$share_down) else c(d$share_up,d$share_down,d$share_inv))
}
both <- subset(read_summary("combined_locations.tsv"),geometry=="lab_summit" & tss==1000 &
               chromset=="chr1-19,X")
both_at <- function(id) {
  q <- subset(both,label==id)
  100*q$frac[match(c("up","invariant","down"),q$direction)]
}
s(140,c(both_at(ac),-100*get_row(ac,"Intron")$down_minus_inv))
d <- get_row(ac0,distal)
s(143,100*c(d$share_down,d$share_inv,d$share_up))
s(144,both_at(ac0))
d <- get_row(ac0)
s(145,c(100*c(d$share_up,d$share_down),-interval(d,"down_minus_up")[c(1,3,2)]),2)
s(146,-100*c(get_row("P12_H3K27ac_0805",shape="window401",generation="A")$down_minus_up,
             get_row("P12_H3K27ac_0514",shape="window401",generation="A")$down_minus_up))
for (j in 1:3) {
  d <- get_row(me0,names[j])
  old <- get_row("P12_H3K27me3_0805CT",names[j],"window401",generation="A")
  z <- if (j==1L) c(100*c(d$share_up,d$share_inv),interval(d,"up_minus_inv"),
                              100*c(old$share_up,old$share_inv)) else
       c(100*c(d$share_down,d$share_inv),interval(d,"down_minus_inv"),
         if (j==2L) 100*old$down_minus_inv else interval(old,"down_minus_inv"))
  s(150+j,z)
}
s(154,100*get_row(me0)$share_down)
previous_tv <- subset(read_summary("tv_distance.tsv"),gen=="A" & a=="down" & b=="invariant")
s(170,previous_tv$TV[match(c(me,"P12_H3K27me3_0805CT"),previous_tv$label)])
age_old <- subset(read_summary("h3k27me3_cross_age.tsv"),gen=="A" & tss==1000)
get_age <- function(d,f,z) {
  u <- subset(d,category==f & stat==z)
  stopifnot(nrow(u)==1L)
  100*as.numeric(u[c("adult_minus_p12","lo","hi")])
}
s(179,c(100*get_row(me0)$share_up,100*get_row(me)$share_up,
          get_age(age,"Promoter","share_inv")[1],get_age(age,distal,"share_inv")[1],
          get_age(age_old,"Promoter","share_up")[1],get_age(age_old,distal,"share_up")[1]))
s(180,c(100*get_row(me0)$share_down,100*get_row(me)$share_down,
          get_age(age_old,"Promoter","share_down")[1],get_age(age_old,distal,"share_down")))
d <- get_row(atac)
s(191,c(100*c(d$p_up_given_cat,d$n_up/sum(d$n_up,d$n_down,d$n_inv)),interval(d,"logOR_up_in_cat",1)))
g <- subset(gen,label==atac)
s(192,100*c(g$share_up,g$share_invariant))
u <- get_row(atac,shape="summit_1to1")
v <- get_row(atac,shape="lab_summit_excl_flagged")
s(193,c(100*c(u$share_up,u$share_inv,v$share_up,v$share_inv)),2)
s(215,100*c(get_row(ub,shape="fullpeak")$share_all,get_row(ub)$share_all),3)

fold <- subset(read_summary("fold_by_category.tsv"),geometry=="lab_summit" & tss==1000 & chromset=="chr1-19,X")
number <- function(id,f) {
  q <- subset(fold,label==id & category==f)
  as.numeric(q[c("mean_Fold","mean_lo","mean_hi","frac_Fold_negative","n")])
}
r <- number(ub,"Promoter")
s(109,c(number(ub,distal)[1],number(ub,"Intron")[1],r[1:3],number(ub,"Exon/UTR")[1],100*r[4]))
r <- number(atac,"Promoter")
s(196,range(fold$mean_Fold[fold$label==atac]))
s(197,c(r[1:3],100*r[4],r[5]))
width <- subset(read_summary("width_adjusted.tsv"),tss==1000 & grepl("lw",model))
width_values <- function(id,shape,type="promoter_any",z="down") {
  d <- subset(width,label==id & geometry==shape & outcome==type & term==paste0("C(cls)[T.",z,"]"))
  stopifnot(nrow(d)==1L)
  exp(as.numeric(d[c("logOR","lo","hi")]))
}
s(116,c(width_values(ub,"summit_1to1"),width_values(ub,"fullpeak")))
s(119,c(interval(get_row(ub),"up_minus_inv")[1],width_values(ub,"summit_1to1",z="up"),
        100*get_row(ub,"Exon/UTR")$down_minus_inv,100*get_row(ub,distal)$down_minus_inv))
# Compare the independent review with the full-precision calculations,
# before checking how rounded text in one table affected the next.
contrasts <- read_summary("workbook_effects.tsv")
conditionals <- read_summary("workbook_conditionals.tsv")
wider <- read_summary("wide_distances.tsv")
promoters <- read_summary("wide_promoters.tsv")
models <- read_summary("workbook_odds.tsv")
ages <- read_summary("workbook_age_effects.tsv")
write2 <- function(line,z) add(check(line,z,"second review"))
d <- subset(conditionals,label==ub)
write2(53,with(d,c(promoter_down,promoter,100*promoter_down/promoter,
                   other_down,other,100*other_down/other)))
write2(54,values(contrasts[1,]))
write2(55,100*with(get_row(ub),c(share_down,share_inv,share_up)))
for (i in 2:7) write2(54+i,values(contrasts[i,]))
write2(62,c(d$promoter_up,d$promoter_down))
write2(63,values(wider[1,]))
write2(64,values(promoters[1,]))
write2(65,values(models[4,]))
write2(66,values(models[3,]))
old <- read_summary("v2_promoter_counts.tsv")
write2(67,c(read_summary("v2_loss_odds.tsv")$logOR,old$prom[1:2],old$prom[2],old$n[2],
    100*old$prom[2]/old$n[2],old$prom[3],old$n[3],100*old$prom[3]/old$n[3]))
write2(89,with(get_row(atac),c(100*c(share_up,share_inv,share_down),k_up,k_inv,k_down)))
for (i in 1:3) write2(89+i,values(contrasts[c(8,10,11)[i],]))
write2(93,contrasts$est[c(12,15,13,14)])
write2(94,with(subset(conditionals,label==atac),c(percent_negative,promoter)))
write2(95,c(read_summary("retained_atac.tsv")$percent[c(1,3)],values(promoters[4,])))
write2(96,values(promoters[3,]))
write2(97,values(models[7,]))
for (i in 1:5) write2(118+i,values(contrasts[c(19,20,24,21,22)[i],]))
write2(124,c(values(wider[2,]),values(wider[3,])))
for (i in 1:2) {
  row <- ages[c(1,4)[i],]
  write2(124+i,c(row$P12_pct,row$adult_pct,values(row)))
}
paired <- read_summary("workbook_distances.tsv")
for (j in 1:3)
  add(check(128+j,values(paired[j,]),"second review",field=2:4,excerpt=second[128+j]))
add(check(105,values(contrasts[9,]),"second review",excerpt=second[105]))
add(check(106,100*c(get_row(atac,"Intron")$down_minus_inv,get_row(atac,distal)$down_minus_inv),
      "second review",excerpt=second[106]))
record <- do.call(rbind,audit)
write_precise(record,file.path(proof,"94c22_report.tsv"))
print(table(record$source,record$pass))
print(subset(record,!pass))
cat(nrow(record),"displayed values from",length(unique(paste(record$source,record$line))),"lines\n")
