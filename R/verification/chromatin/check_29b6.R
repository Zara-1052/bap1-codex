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
out <- "29_polycomb/tables/screen"
# The original reduced binary32 data at single precision and printed
# the shortest round-trip value. Allow 2e-6 for these means and split
# correlations. Signed counts and zero thresholds stay exact.
continuous <- c("control","mutant","mean","median","p10","p90","split_r","split_rho")
compare_tables("29b6_members",new("screen_members.tsv"),old("screen_members.tsv"),c("window","group"),
             continuous,atol=2e-6,thresholds=setNames(rep(list(0),length(continuous)),continuous))
d <- as.data.table(read_parquet(file.path(retained,"ub_anchor.parquet")))
d <- d[eligible & !held]
labels <- d[,.(landmark,chrom,center)]
active <- d$direction=="gain" & d$epi_ac
labels[,all_gain:=d$direction=="gain"]
labels[,gain_ac:=active]
labels[,gain_ac_loss:=active & d$ac_loss]
labels[,gain_ac_no_me3:=active & !d$epi_me3]
labels[,gain_ac_distal:=active & d$tss_dist>2000L & !d$cgi]
labels[,gain_ac_promoter:=active & d$tss_dist<=2000L]
labels[,gain_paper:=all_gain & d$normal_ac]
labels[,gain_external:=all_gain & d$ext_ac_P60 %in% 2L]
labels[,ac_other:=d$direction=="other" & d$epi_ac]
labels[,ac_loss:=d$direction=="loss" & d$epi_ac]
labels[,no_ac_gain:=all_gain & !d$epi_ac]
labels[,active_enh_gain:=all_gain & d$wt_active_enh]
labels[,active_prom_gain:=all_gain & d$wt_active_prom]
compare_tables("29b6_membership",new("screen_labels.tsv.gz"),labels,"landmark")
