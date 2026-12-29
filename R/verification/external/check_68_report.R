# Rscript verification/external/check_68_report.R
# Recompute all numeric table cells in the four remaining result
# narratives. Strand and Bap1 tables have their own tests.
source("verification/external/nano_compare.R")
get_rows <- function(document,pattern) {
  text <- readLines(file.path(dirname(nano_reference),paste0(document,".md")))
  rows <- grep(paste0("^\\| ",pattern),text,value=TRUE)
  lapply(rows,function(line) trimws(strsplit(line,"|",fixed=TRUE)[[1]][-1]))
}
numbers <- function(row) {
  x <- gsub("−","-",gsub("[,%]","",row),fixed=TRUE)
  unlist(strsplit(x," *[→–] *"),use.names=FALSE)
}
record <- function(section,label,printed,computed) {
  printed <- numbers(printed)
  if (length(computed)!=length(printed)) {
    print(list(section,label,printed,computed))
    stop("Different number of cells")
  }
  digits <- ifelse(grepl(".",printed,fixed=TRUE),nchar(sub(".*[.]","",printed)),0)
  reported <- as.numeric(printed)
  corrected <- round(computed,digits)
  stopifnot(!anyNA(reported),!anyNA(computed))
  data.frame(section,label,field=names(computed),reported,digits,actual=unname(computed),
        corrected=unname(corrected),changed=unname(corrected)!=reported,
        sign_changed=unname(sign(corrected))!=sign(reported),row.names=NULL)
}
report <- list()
# 1. All-depth rows for both mice and both preparations.
samples <- read_tsv("68_nanopore/tables/samples.tsv")
totals <- read_tsv("68_nanopore/tables/public_totals.tsv")
rows <- get_rows("inputs","CBM")
stopifnot(length(rows)==4)
for (row in rows) {
  sample <- row[4]
  z <- samples[samples$sample==sample,]
  stopifnot(row[1]==paste0("CBM",z$mouse),row[2]==z$biosample,as.integer(row[3])==z$tech)
  x <- totals[totals$sample==sample & totals$minimum==1,]
  report[[sample]] <- record("inputs",sample,row[5:8],unlist(x[c("median","calls","pct_M","pct_H")]))
}
control <- subset(read_tsv("68_pairs/tables/wga_controls.tsv"),standard=="both")
rows <- get_rows("inputs","(≤70%|>70%|Combined)")
stopifnot(length(rows)==3)
for (row in rows) {
  k <- if (row[1]=="Combined") "all" else sub("%","",row[1])
  x <- control[control$gc_upper==k,]
  report[[paste("control",k)]] <- record("inputs",k,row[2:6],unlist(x[c("calls","h","m","H_per_100","H_per_100_modified")]))
}

# 2. The same measured slopes can have different denominators.
amount <- subset(read_tsv("68_amount/tables/key_slopes.tsv"),predictor=="TM")
rows <- get_rows("amount","(Different dyads|Strands of|\\| )")
stopifnot(length(rows)==6)
for (i in seq_along(rows)) {
  row <- rows[[i]]
  kind <- if (i<=3) "dyad" else "strand"
  y <- amount[amount$group==tolower(row[2]) & amount$kind==kind,]
  v <- setNames(y$value,y$outcome)[c("T","amount","composition","H","share_weighted")]
  report[[paste("amount",i)]] <- record("amount",paste(kind,row[2]),row[3:7],v)
}
joint <- subset(read_tsv("68_pairs/tables/cooccurrence_counts.tsv"),
               group=="loss" & score=="TM" & min_mod==1 & split==11)
rows <- get_rows("amount","(Lower H amount|Higher H share|Both lower|Higher amount)")
stopifnot(length(rows)==4)
for (i in seq_along(rows)) {
  measure <- c("H_lower","S_higher","H_lower_S_higher","H_higher_S_lower")[i]
  fields <- paste(c("CBM2","CBM3","both"),measure,sep="_")
  report[[paste("joint",i)]] <- record("amount",measure,rows[[i]][2:4],unlist(joint[fields]))
}

# 3. Each reported scaled residual uses a separate response base.
ranks <- subset(read_tsv("68_rank/tables/rank_check.tsv"),metric=="residual" & sample=="mice")
rows <- get_rows("measurement","(All reported outcomes|Valid calls)")
stopifnot(length(rows)==4)
for (i in seq_along(rows)) {
  row <- rows[[i]]
  base <- if (row[1]=="All reported outcomes") "reported" else "valid"
  panel <- ranks[ranks$threshold==as.integer(row[2]) & ranks$base==base,]
  v <- setNames(panel$value,panel$group)[c("both","opposed","reference_plus")]
  report[[paste("rank",i)]] <- record("measurement",paste(base,row[2]),row[3:5],v)
}

# 4. Match the printed tissue series and the secondary endpoint table.
y <- subset(read_tsv("68_tissues/tables/cortex.tsv.gz"),version=="neuron" & estimate=="common_TM")
n <- subset(read_tsv("68_tissues/tables/cortex_support.tsv"),version=="neuron" & kind=="strand")
rows <- get_rows("tissues","(Cerebellar loss|Cerebellar stable|Cortical loss|Cortical stable|Loss in both)")
labels <- c("Cb_loss","Cb_stable","Li_loss","Li_stable","Li_loss_Cb_stable","Li_stable_Cb_loss","Li_loss_Cb_loss")
stopifnot(length(rows)==length(labels))
for (i in seq_along(rows)) {
  k <- labels[i]
  z <- y[y$group==k,]
  support <- unique(range(n$dyads[n$group==k]))
  names(support) <- c("low_n","high_n")[seq_along(support)]
  slopes <- setNames(z$value,paste(z$kind,z$measure,sep="_"))
  report[[paste("tissue",i)]] <- record("tissues",k,rows[[i]][2:6],c(support,
     slopes[c("dyad_ACE_H","dyad_nanopore_H","strand_ACE_H","strand_nanopore_H")]))
}
endpoints <- read_tsv("68_tissues/tables/endpoint_summary.tsv")
rows <- get_rows("tissues","(Cortical ACE vs |Cerebellar nanopore vs )")
stopifnot(length(rows)==4)
for (row in rows) {
  tissue <- if (startsWith(row[1],"Cortical")) "cortex" else "cerebellum"
  ref <- sub(".* vs ","",row[1])
  z <- endpoints[endpoints$tissue==tissue & endpoints$reference==ref,]
  slope <- z[z$metric!="h_late",]
  v <- c(dyad=slope$width_100[slope$kind=="dyad"],dyad_matched=slope$width_5[slope$kind=="dyad"],
     strand=slope$width_100[slope$kind=="strand"],strand_matched=slope$width_5[slope$kind=="strand"],
     late=z$width_5[z$metric=="h_late"])
  report[[row[1]]] <- record("tissues",row[1],row[2:4],v)
}
results <- dplyr::bind_rows(report)
print(table(results$section,results$changed))
print(subset(results,changed))
write_precise(results,"verification/external/68_report.tsv")
cat(nrow(results),"printed results checked\n")
