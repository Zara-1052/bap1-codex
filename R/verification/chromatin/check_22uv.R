# Rscript verification/chromatin/check_22uv.R from research/R
# The historical pictures print to three or four digits. Compare the
# underlying values at 2e-11 for date grouping, logs and ordinary means.
# Require all assignments, written digits and threshold signs exactly.
source("verification/chromatin/compare_tables.R")
source("shared/precision.R")
history <- "verification/chromatin/history"
registered <- file.path(history,"nine")
earlier <- "22_ubiquitin/tables/historical"
plots <- file.path(earlier,"nine_bands")
main <- file.path(earlier,"main_drafts")
saved <- file.path(history,"check_plots")
dir.create(saved,showWarnings=FALSE)
compare <- function(label,x,y,keys,value) {
  compare_tables(label,x,y,keys,value,atol=2e-11,rtol=0,directory=saved,
                 thresholds=list(value=0,estimate=0,log2_mut_ctrl=0))
}

# 1. Three displays in the first nine-band release ----
source_table <- function(tag) fread(file.path(registered,paste0(tag,"_date_effects.tsv")))
actual <- fread(file.path(plots,"plot_distance.tsv"))
expected <- source_table("distance")[gene_set %in% c("genic","intergenic") &
       exclusion %in% c("all_readable","excl_ctrl_me3_and_diffbind_ub")]
bands <- c("in_peak","0-0.5kb","0.5-1kb","1-2kb","2-5kb","5-10kb","10-20kb","20-50kb",">50kb")
expected[,x:=match(distance,bands)-1L+ifelse(exclusion=="all_readable",-.12,.12)]
expected[,estimate:=mean(log2_mut_ctrl),by=.(gene_set,exclusion,distance)]
stopifnot(all((actual$series=="All readable bins")==(actual$exclusion=="all_readable")),
          all((actual$context=="Inside vM25 gene spans")==(actual$gene_set=="genic")))
compare("profile",actual[,names(expected),with=FALSE],expected,c("date","distance","gene_set","exclusion"),
        c("x","estimate","log2_mut_ctrl"))

choices <- c("q30_dedup","q30_all","q1_dedup","q42_dedup","q30_dedup_lt150","q30_dedup_150to300",
             "flank_2000bp","flank_20000bp","lab_map__lab_labels","full_map__full_labels",
             "me3_vs_quiet_matched_dac","me3_vs_quiet_matched_dacxgenic")
expected <- rbindlist(lapply(c("filters","flank","fullmm10","matched"),source_table))
expected <- expected[setting %in% choices & group %in% c("me3_only_minus_quiet","me3_only_minus_quiet_std_dac",
      "me3_only_minus_quiet_std_dacxgenic")]
expected[,y:=12L-match(setting,choices)]
expected[,estimate:=mean(log2_mut_ctrl),by=setting]
expected[,display:=sprintf("%+.3f",estimate)]
actual <- fread(file.path(plots,"plot_filters.tsv"),colClasses=list(character="display"))
compare("choices",actual,expected,c("date","setting"),c("estimate","log2_mut_ctrl"))
# Transcribed in panel order from the exact PNG at 35ef0c8c.
numbers <- c(-.001,-.002,.005,-.004,.014,-.040,-.044,.068,-.033,-.030,.031,.030)
stopifnot(identical(actual[match(choices,setting),display],sprintf("%+.3f",numbers)))
prior <- c("quiet_intergenic","quiet_genic_unmatched","quiet_genic_filtered",
           "quiet_genic_T1_low","quiet_genic_T2_mid","quiet_genic_T3_top")
expected <- rbind(source_table("expression")[setting=="tierN" & group %in% prior],
                  source_table("matched")[setting=="expression_std_dac_tierN" & group %in% paste0(prior[-1],"_std")])
expected[,x:=match(sub("_std$","",group),prior)-1L+ifelse(setting=="tierN",-.15,.15)]
expected[,estimate:=mean(log2_mut_ctrl),by=group]
actual <- fread(file.path(plots,"plot_expression.tsv"))
stopifnot(all((actual$weighting=="Original")==(actual$setting=="tierN")))
compare("tiers",actual[,!"weighting"],expected,c("date","setting","group"),c("x","estimate","log2_mut_ctrl"))

# 2. Establish the exact inputs for each main graphic without executing it ----
Sys.setenv(GIT_OPTIONAL_LOCKS="0",GIT_NO_LAZY_FETCH="1",GIT_TERMINAL_PROMPT="0")
git <- function(args) system2("git",c("--no-pager","--no-optional-locks","-C","..",args),stdout=TRUE)
prefix <- "investigations/ub_composition"
local <- c("results/lab_scale_effects.tsv","results/date_effects.tsv",
           "sensitivity/results/distance_date_effects.tsv","compartment/matched_contrasts.tsv",
           "lab_trace/results/heldout_density_summary.tsv","esc_control/results/contrasts.tsv",
           "other_assays/results/key_numbers.tsv","results/figure_panelD.tsv")
targets <- file.path(prefix,local)
copies <- file.path("..",targets)
copies[4] <- file.path("..",prefix,"compartment/superseded/matched_contrasts.tsv.halfpair")
copies[7] <- file.path(history,"early_pairs/key_numbers.tsv")
targets[9] <- "investigations/temporal_order/results/level_strata.tsv"
copies[9] <- "../investigations/temporal_order/results/superseded/level_strata.tsv.halfpair"
identity <- list()
for (commit in c("00021e35","93f0b33a")) {
  included <- if (commit=="00021e35") c(1:5,9) else 1:8
  for (i in included) {
    record <- git(c("ls-tree",commit,"--",targets[i]))
    fields <- strsplit(record,"[[:space:]]+")[[1L]]
    stopifnot(fields[2]=="blob",fields[4]==targets[i])
    bytes <- git(c("cat-file","blob",fields[3]))
    hash <- digest::digest(charToRaw(paste0(paste(bytes,collapse="\n"),"\n")),algo="sha256",serialize=FALSE)
    actual <- digest::digest(file=copies[i],algo="sha256")
    stopifnot(identical(actual,hash))
    identity[[paste(commit,i)]] <- data.table(commit,source=fields[4],object=fields[3],sha256=hash,verified_copy=copies[i])
  }
}
fwrite(rbindlist(identity),file.path(saved,"main_inputs.tsv"),sep="\t")
cat(length(identity),"main-figure inputs from both versions matched by SHA-256\n")

# 3. Same scales and distance series as the audited figure in 22r ----
for (label in c("22_plot_A","22_plot_A_mean","22_plot_B","22_plot_B_mean")) {
  field <- fread(file.path("verification/chromatin/fields",paste0(label,".tsv")))
  stopifnot(all(field$beyond==0L),all(field$crossings==0L))
}
domain <- fread(copies[2])[mark=="H2AK119ubLate"]
expected <- rbind(domain[,.(date,y=8L,value=me3_only-quiet)],
                  domain[,.(date,y=7L,value=me3_only-quiet_inter)],
                  domain[,.(date,y=6L,value=me3_only-quiet_genic)])
compare("quiet",fread(file.path(main,"domain_dates.tsv"))[,!"label"],expected,c("date","y"),"value")
compare("quiet_means",fread(file.path(main,"domain_means.tsv"))[,!"label"],
        expected[,.(value=mean(value)),by=y],"y","value")
pc <- fread(copies[4])[focal=="me3_only" & mark=="ub" & age=="adult" & pc %in% c("A(q3-4)","B(q0-1)")]
expected <- pc[,.(y=ifelse(pc=="A(q3-4)",5L,4L),left=min,value=mean,right=max)]
density <- fread(copies[5])[comparison=="me3_all vs quiet_strict5" & decile %in% 4:6]
expected <- rbind(expected,density[,.(y=3L,left=min(diff_min),value=mean(diff_mean),right=max(diff_max))])
compare("ranges",fread(file.path(main,"matched.tsv"))[,!"label"],expected,"y",c("left","value","right"))
esc <- fread(copies[6])[mark=="ub" & mode=="all" & mask=="esc" & contrast=="me3_only-quiet",.(pair,second=estimate)]
esc[,first:=c(-.427,-.452)[match(pair,c("rep1","rep2"))]]
esc[,mean_corrected:=first]
compare("esc",fread(file.path(main,"esc_pair_values.tsv"))[,.(pair,first,second,mean_corrected)],esc,"pair","second")

# 4. Separate the incorrect local dot from a different null comparison ----
first <- readLines(file.path(history,"edits/efdc8676cb.diff"))
stopifnot(any(grepl("np.array([0.08, 0.12, 0.16])",first,fixed=TRUE)),
          any(grepl("Aqua: mean and range over dates or splits",first,fixed=TRUE)))
old_dates <- grep("^local250 all n ",readLines("../reviews/opus_audit/code_delegates_1/logs/c1_specific_aggregate.log"),
                  value=TRUE)
printed <- as.numeric(strsplit(gsub("\\[|\\]","",old_dates)," +")[[1]][9:12])
dates <- fread(file.path(main,"local_dates.tsv"))[order(date)]
stopifnot(all(dates$n_then==14303L),all(round(dates$aggregate_then,3L)==printed))
expected <- data.table(version=c("first","mean_corrected"),left=.08,
                       value=c(.12,sum(dates$aggregate_then)/4),right=.16)
background <- fread(copies[7])[assay=="H2AK119ub_adult_reference" & quantity=="adj_me3_only"]
expected <- rbind(expected,background[,.(version="second",left=min,value=mean,right=max)])
compare("changed",fread(file.path(main,"changed_row.tsv"))[,.(version,left,value,right)],
        expected,"version",c("left","value","right"))
print(expected)
stopifnot(round(mean(dates$aggregate_then),2L)!=.12,all(round(range(dates$aggregate_then),2L)==c(.08,.16)))

# 5. Compare the two sets of deciles with the respective original inputs ----
curves <- fread(copies[9])[stratifier=="ctrl_ac_level",.(ub=mean(ub_eff_heldout),ac=mean(ac_eff)),by=q]
curve <- function(x) melt(x,id.vars="q",variable.name="mark",variable.factor=FALSE)
expected <- merge(curve(curves),curve(fread(copies[8])),by=c("q","mark"),suffixes=c("_first","_second"))
expected[,decile:=q+1L]
expected[,change:=value_second-value_first]
compare("activity",fread(file.path(main,"activity.tsv")),expected,c("mark","decile"),
        c("value_first","value_second","change"))
cat("Three original sensitivity figures and both main drafts compared. Local correction isolated.\n")
