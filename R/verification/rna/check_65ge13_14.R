# Rscript verification/rna/check_65ge13_14.R in mariner_env from research/R.
source("verification/rna/exposure_checks.R")
checks <- arrays <- list()
ref <- "verification/rna/iterations/gst/report"
x <- read_local("count_recheck.rds")
for (label in names(x)) {
  observed <- x[[label]]
  expected <- read4(paste0(label,"_effects.tsv.gz"),coordinates)
  fields <- c("row_id","source_idx","chrom","zero_based_start","exclusive_end","Annotation",
     "archived","mark","original_call","effect","beta","p","q","call")
  checks[[label]] <- compare_sheet(observed[fields],expected[fields],label,
     key=c("row_id","mark"),atol=1e-8,rtol=0,hits="q",signed="beta")
  # The exported effect files retain 15 significant digits. Use
  # the relative tolerance for probabilities rather than an absolute
  # difference, especially for the smallest measured tail.
  id <- function(d) paste(d$row_id,d$mark)
  i <- match(id(observed),id(expected))
  arrays[[label]] <- rbind(tails(paste(label,"p"),observed$p,expected$p[i]),
                            tails(paste(label,"q"),observed$q,expected$q[i]))
  measured <- read4(paste0(label,".tsv.gz"),coordinates)
  lab <- read_gst(paste0(label,".rds"),new_counts)
  samples <- read_gst(paste0(sub("_.*","",label),"_samples.tsv"),new_counts)
  columns <- unlist(lapply(c("mc","hmc","modc","total_c"),function(mark) paste0(samples$sample_id,"_",mark)))
  projection <- c("row_id","zero_based_start","exclusive_end","eligible","archived","newly_testable",columns)
  checks[[paste(label,"pools")]] <- compare_sheet(lab[projection],measured[projection],
      paste(label,"all regions and integers"),key="row_id",atol=0,rtol=0)
}
fields <- c("stage","unit","row_id","mark","chrom","zero_based_start","exclusive_end","original_call","call")
checks$changed <- compare_sheet(read_local("changed_calls.tsv")[fields],read4("changed_calls.tsv",coordinates)[fields],
                              "changed calls",key=fields[1:4])
P12 <- subset(read_local("count_families.tsv"),stage=="P12")
stopifnot(all(P12$newly_measured[P12$unit=="peaks"]==22),
          P12$significant[P12$unit=="genes" & P12$mark=="mc"]==1179,
          P12$down[P12$unit=="genes" & P12$mark=="mc"]==1074)
positive <- read_local("positive_effects.tsv")
stopifnot(all(positive$positive==c(10781,12134)),all(positive$reference_positive==c(8592,9126)),
          positive$called_loss[1]==1291,positive$below_threshold[1]==10213,round(positive$median_pp[1],2)==1.75)
checks$joint <- compare_local("joint_totals.tsv",
   y=data.frame(genes=20109,joint=5559,point_inside=3627,supported_inside=179,above=534,below=9,unresolved=4837))
stopifnot(setequal(read_local("ambiguous_starts.tsv")$name,c("Gm28040","Ptp4a1")))
checks$odds <- compare_local("reported_omissions.tsv",y=read4("odds.tsv",ref))
odds <- read_local("reported_odds.tsv")
checks$reported_odds <- compare_sheet(round(odds[c("OR","lo","hi")],4),
        data.frame(OR=c(3.2420,3.7752,1.2988,1.5486,2.3554),lo=c(2.9714,3.3764,1.1153,1.3625,1.9291),
                   hi=c(3.5371,4.2210,1.5124,1.7602,2.8758)),"reported four-decimal odds",atol=0,rtol=0)
checks$assignments <- compare_local("exposure_means.tsv",y=read4("assignments.tsv",ref),
          keys=c("pairs","early","adult","test_sex","arm","omitted"),tol=1e-10)
for (pairs in c(6,3)) {
  stem <- paste0("rematch_ub_",pairs,"_windows")
  d <- as.data.frame(readRDS(file.path("59_masking/tables",paste0(stem,".rds"))))
  expected <- read_parquet(file.path("../investigations/masking/results",paste0(stem,".parquet")),
             c("scenario","early","adult","test_sex","arm","site","weight","lab_pos",
               "chrom","start","total_adult","lab_logFC"))
  y <- subset(expected,scenario=="read_only")
  v <- d[d$scenario=="read_only",names(y)]
  checks[[stem]] <- compare_sheet(v,y,stem,key=c("early","adult","test_sex","site"),
                atol=1e-10,rtol=1e-10,signed=c("weight","total_adult","lab_logFC"))
}
intervals <- read_local("exposure_intervals.tsv")
checks$amount <- compare_sheet(round(intervals[c("KR","Ac","difference","lo","hi")],2),
         data.frame(KR=c(-7.46,-7.26),Ac=c(7.36,7.70),difference=c(-14.82,-14.96),
                    lo=c(-16.06,-16.34),hi=c(-13.58,-13.58)),"read-only printed amounts",atol=0,rtol=0)
checks$fold <- compare_sheet(round(intervals[c("KR_exposure","Ac_exposure")],3),
     data.frame(KR_exposure=c(.754,.815),Ac_exposure=c(.754,.815)),"read-only matched exposure",atol=0,rtol=0)
finish_gst(checks,"e13_14")
finish_arrays(arrays,"e13_14_tails")
