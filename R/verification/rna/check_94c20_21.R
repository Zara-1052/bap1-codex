# Rscript verification/rna/check_94c20_21.R from research/R in mariner_env.
source("verification/rna/chip_checks.R")
files <- read_summary("bed_matches.tsv")
record <- readRDS(file.path(table_dir,"bed_keys.rds"))
membership <- readRDS(file.path(table_dir,"assay_membership.rds"))
checks <- raw <- list()
ordered <- function(x) paste(x,ave(seq_along(x),x,FUN=seq_along))
key <- function(d) paste0(d[[1]],":",d[[2]],"-",d[[3]])
path <- function(label) {
  names <- c(P12_H2AK119ub="250823_Bap1_early_K119ub",P12_H3K27ac="261031_P12_K27ac_fullpeak",
             P12_H3K27me3="261031_P12_K27me3_fullpeak")
  file.path(dpa,"early",names[label],paste0(names[label],"_diffbind_results_ap.txt"))
}
for (label in later) {
  x <- read_frame(file.path(main,"inputs",paste0("B_",label,".parquet")))
  y <- if (startsWith(label,"P12")) read.delim(path(label),quote="",na.strings=c("NA","")) else
            read_frame(file.path(main,"inputs",paste0("T_",label,".parquet")))
  full <- c("Peak_Chr","Peak_Start","Peak_End")
  summit <- c("seqnames","start","end")
  i <- match(key(y[full]),key(x[full]))
  test <- data.frame(row=seq_len(nrow(y))-1L,y[c(full,"Summit_Chr","Summit_Start","Summit_End","Fold","FDR")],
       workbook_row=i-1L,present=!is.na(i),missing=is.na(y$Summit_Start),primary=y$Peak_Chr %in% primary,
       cls=signal_class(y),same_class=signal_class(y)==signal_class(x)[i],
       fold_difference=y$Fold-x$Fold[i],fdr_difference=y$FDR-x$FDR[i])
  checks[[label]] <- check_chip(paste(label,"joined rows"),membership[[label]],test)
  raw[[label]] <- part4(paste(label,"FDR"),membership[[label]]$FDR,test$FDR,1e-8,relative=TRUE,cut=.05)
  for (k in which(files$label==label)) {
    f <- files[k,]
    y <- read.table(f$path,sep="\t",header=FALSE)
    stopifnot(digest::digest(f$path,file=TRUE,algo="sha256")==f$sha256)
    draw <- signal_class(x)==f$direction
    value <- key(x[draw,if(f$kind=="summit") summit else full])
    id <- key(y)
    converted <- transform(y,V2=V2+1L)
    ids <- ordered(value)
    key_ref <- data.frame(row=which(draw)-1L,id=value,
                literal=match(ids,ordered(id)),converted=match(ids,ordered(key(converted))))
    tag <- paste(f$stem,f$kind,f$direction)
    checks[[tag]] <- check_chip(tag,record[[tag]]$identity,key_ref,tol=0)
    key_export <- data.frame(row=seq_along(id),id,unmatched=!ordered(id) %in% ids)
    checks[[paste(tag,"published")]] <- check_chip(paste(tag,"published"),record[[tag]]$export,key_export,tol=0)
  }
}
p <- path("P12_H3K27ac")
reported <- read.delim(sub("_ap[.]txt$",".txt",p))
bed <- read.table(sub("_diffbind_results_ap[.]txt$","_summits_400bp.bed",p))
converted <- transform(bed,V2=V2+1L)
known <- read_summary("p12_export_keys.tsv.gz")
raw$identity <- part4("P12 H3K27ac full export",known$full,match(key(converted),key(reported)))
raw$width <- part4("P12 H3K27ac full width",known$width,reported$width[known$full])
raw$matched <- part4("P12 H3K27ac no summit matches",colSums(!is.na(known[c("summit","literal_full","literal_summit")])),
                   rep(0,3))
rules <- read_summary("matching_rules.tsv")
raw$script <- part4("stored script choices",rules$choice,c("first","last","first"))
raw$source <- part4("exported objects",sub(".*[(]([^,]*),.*","\\1",rules$bed_export),
                    c("summits_gr","summit_regions","summit_regions"))
raw$truth <- part4("thirty matching release exports",sum(files$tests==files$matched &
      files$exported==files$matched & files$same_order==files$matched),30L)

# Form comparisons using the original matched feature tables.
older <- subset(read_ref("contrasts.tsv.gz"),bins=="coarse")
gencode <- read_ref("gencode_vM25_check.tsv")
cross <- read_summary("other_releases.tsv")
target <- subset(older,gen=="B" & geometry=="lab_summit" & tss==1000 & chromset=="chr1-19,X")
key_id <- function(...) paste(...,sep="/")
left <- match(key_id(cross$target,cross$category),key_id(target$label,target$category))
old <- subset(older,gen=="A")
right <- match(key_id(cross$label,cross$category,cross$tss,cross$chromset,cross$geometry),
               key_id(old$label,old$category,old$tss,old$chromset,old$geometry))
alternate <- match(key_id(cross$label,cross$gen,cross$geometry),key_id(gencode$label,gencode$gen,gencode$flag))
stopifnot(!anyNA(left),all(is.na(right)!=is.na(alternate)))
indexed <- function(d,i,stat) {
  m <- as.matrix(d[unique(stat)])
  stopifnot(is.numeric(m))
  m[cbind(i,match(stat,colnames(m)))]
}
for (suffix in c("","_lo","_hi")) {
   field <- paste0(cross$stat,suffix)
   lab <- indexed(target,left,field)
   ref_alt <- ifelse(is.na(alternate),indexed(old,right,field),
                      indexed(gencode,alternate,sub("_inv","_invariant",field)))
   a <- paste0("lab",suffix)
   b <- paste0("alt",suffix)
   raw[[a]] <- part4(paste("release",a),cross[[a]],lab,1e-10,sign_test=TRUE)
   raw[[b]] <- part4(paste("release",b),cross[[b]],ref_alt,1e-10,sign_test=TRUE)
}
rate <- read_summary("atac_share_shifts.tsv")
for (bins in c("fine","coarse")) {
  x <- subset(read_ref(paste0("fractions_",bins,".tsv.gz")),label=="adult_ATAC" & tss==1000 &
           chromset=="chr1-19,X")
  d <- rate[rate$bins==bins,]
  id <- key_id(x$cls,x$category,x$geometry)
  i <- match(key_id(d$cls,d$category,"lab_summit"),id)
  j <- match(key_id(d$cls,d$category,d$geometry),id)
  raw[[bins]] <- part4(paste("ATAC",bins,"share change"),d$change_pp,
                                    100*(x$k[j]/x$n[j]-x$k[i]/x$n[i]),1e-12,sign_test=TRUE)
}
ub <- read_summary("ub_odds_range.tsv")
ref_ub <- subset(older,category=="Promoter" & startsWith(label,"adult_H2AK119ub"))
checks$ub <- check_chip("loss OR all eligible populations",ub,ref_ub[names(ub)],
              c("gen","label","geometry","tss","chromset"),tol=1e-10)
finish_chip(checks,"20_21")
chip_arrays(raw,"20_21_identities")
