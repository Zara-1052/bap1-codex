# Rscript verification/rna/check_94c21bc.R after check_94c22_text.R from research/R.
source("verification/rna/chip_checks.R")
record <- read.delim(file.path(proof,"94c22_report.tsv"))
miss <- subset(record,!pass)
rounding <- read_summary("rounded_intermediates.tsv")
stopifnot(identical(as.integer(miss$line),c(144L,58L,92L,123L,124L,131L)))
raw <- list(printed=part4("archived display from rounded intermediate",rounding$intermediate,miss$shown),
             corrected=part4("correct display",rounding$direct,miss$direct),
             linked=part4("unrounded sources",rounding$unrounded,miss$unrounded,1e-12,sign_test=TRUE),
             signs=part4("changed signs",rounding$sign_changed,rep(FALSE,nrow(miss))))
method <- read_summary("promoter_method.tsv")
stopifnot(method$version=="1.42.1",method$default_start== -3000L,method$default_end==3000L,
          method$first=="Promoter",method$inclusive,method$split_from_2kb)
original <- data.table::fread(file.path(main,"annotated.tsv.gz"),sep="\t",quote="",na.strings="")
labels <- read_summary("promoter_labels.tsv")
sets <- subset(read_summary("region_sets.tsv"),geometry=="lab_summit")
original <- original[startsWith(annotation,"Promoter")]
original[,label:=sets$label[findInterval(uid,sets$first)]]
original <- original[uid<=sets$last[match(label,sets$label)]]
ref <- original[,.(n=.N,min_abs=min(abs(distanceToTSS)),max_abs=max(abs(distanceToTSS)),
              on_boundary=sum(abs(distanceToTSS) %in% c(1000L,2000L,3000L))),
              by=.(label,window=tss,name=annotation)]
checks <- list(bands=check_chip("empirical bands",labels,ref,c("label","window","name"),tol=0))
finish_chip(checks,"21c")
chip_arrays(raw,"21b")
