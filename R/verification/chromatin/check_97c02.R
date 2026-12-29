source("verification/chromatin/discussion/check_display.R")

marks <- fresh("mark_offsets")
other <- read_source("../reviews/opus_audit/offset_marks/results/summary_by_set.tsv")
chosen <- other[set_id %in% marks$set_id,.(set_id,n_ctrl,n_mut,pooled=offset_pooled,
                   date_mean=ifelse(set_id %in% c("adult_ub","adult_ac","adult_me3"),offset_paired_mean,NA))]
compare_tables("97c02_marks",marks[,names(chosen),with=FALSE],chosen,"set_id",
               c("pooled","date_mean"),1e-12)
reported <- list()
for (i in 1:7) {
  id <- paste0("N",200+i)
  part <- trimws(strsplit(passage(id),"|",fixed=TRUE)[[1]])
  stopifnot(identical(marks$mark_name[i],part[2]))
  desc <- paste(marks$method[i],"over the specified run membership.")
  reported <- c(reported,list(
    claim(id,paste(part[2],"offset"),part[3],marks$offset[i],if (i<=3) 3 else 2,
          "mark_offsets.tsv",explanation=desc),
    claim(id,paste(part[2],"percentage"),part[4],marks$percent[i],0,
          "mark_offsets.tsv","percent")))
}
toy <- fresh("example_percentile")
different <- fresh("example_populations")
same <- fresh("example_enrichment")
for (i in 1:3) {
  id <- paste0("N",109+i)
  tokens <- trimws(strsplit(passage(id),"|",fixed=TRUE)[[1]])
  reported <- c(reported,list(
      claim(id,"control",tokens[3],toy$control[i],-1,"example_percentile.tsv","arbitrary"),
      claim(id,"unscaled mutant",tokens[4],toy$mutant[i],-1,"example_percentile.tsv","arbitrary"),
      claim(id,"scaled mutant",tokens[5],toy$rescaled_mutant[i],if(i==2) 0 else 1,
            "example_percentile.tsv","arbitrary")))
  id <- paste0("N",341+i)
  tokens <- trimws(strsplit(passage(id),"|",fixed=TRUE)[[1]])
  reported <- c(reported,list(
     claim(id,"control",tokens[3],different$control[i],-1,"example_populations.tsv","arbitrary"),
     claim(id,"mutant",tokens[4],different$mutant[i],-1,"example_populations.tsv","arbitrary"),
     claim(id,"percent change",tokens[5],different$percent[i],0,"example_populations.tsv","percent")))
}
file <- "example_percentile.tsv"
ratios <- "example_enrichment.tsv"
reported <- c(reported,list(
  claim("N106","imposed increase","20%",100*(toy$mutant[1]/toy$rescaled_mutant[1]-1),0,file,"percent"),
  claim("N116","apparent loss","17%",-toy$apparent_percent[1],0,file,"percent"),
  claim("N117","actual gain","50%",toy$initial_percent[2],0,file,"percent"),
  claim("N117","apparent gain","25%",toy$apparent_percent[2],0,file,"percent"),
  claim("N118","actual loss","20%",-toy$initial_percent[3],0,file,"percent"),
  claim("N118","apparent loss","33%",-toy$apparent_percent[3],0,file,"percent"),
  claim("N499","control ratio","10×",same$ratio[1],-1,ratios,"fold"),
  claim("N500","mutant ratio","2.5×",same$ratio[2],-1,ratios,"fold"),
  claim("N502","change in domain","zero",diff(same$domain),-1,ratios,"arbitrary",target=0),
  claim("N504","loss of relative enrichment","75%",-same$relative_percent[2],0,ratios,"percent")))
iq <- fresh("iqsec3_scale_direction")
stopifnot(all(iq$moves_in_reported_direction==(iq$mark_name!="H3K27me3")))
save_checks("97c02",do.call(rbind,reported))
