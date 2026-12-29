# Rscript verification/contacts/check_66u.R
# Independent selections and transforms from the archived source tables.
# Nine-digit printed points retain 5.1e-9 relative tolerance. For the
# spatial DNA bars, compare the four rounded float32 fields exactly.
source("verification/contacts/compare.R")
source("shared/measurements.R")
old <- "../investigations/noncg/results"
read <- function(file) fread(file.path(old,file))
plot <- function(label) readRDS(file.path("66_noncg/tables",paste0("plot_",label,".rds")))
a <- plot("readout")
b <- plot("motif")
c <- plot("spatial")
checks <- list()
gst <- as.data.table(read_parquet(file.path(old,"GST401_inputs.parquet")))
curves <- gst[!is.na(CAC_delta),.(chr,row,start,end,group,CAC_delta)]
setorder(curves,group,CAC_delta)
curves[,fraction := rank(CAC_delta,ties.method = "first")/.N,by = group]
checks$curve <- check_columns(a$curves,curves,"readout A",tolerance = 1e-13,exact = c("row","start","end"))
x <- read("pilot_pair_summary.tsv.gz")[feature == "GST401" & aggregation == "matched_pair" & context == "CAC" &
          (subset == "clean" | (group == "up" & subset %in% c("sec56_CGnotincr","CpGabsent")))]
names <- c("m3201_c3139","m3391_c3139","m3201_c3200","m3391_c3200")
q <- rbindlist(lapply(names,function(field) x[,.(method,group,subset,comparison = field,pp = get(field),delta_pp)]))
checks$pilot <- check_columns(a$pilot,q,"readout B",c("method","group","subset","comparison"),
                             tolerance = 1e-10,relative = 5.1e-9)
m <- read("GST401_sensitivity.tsv")[outcome == "Fold" & model %in% c("old","new","new_CH","new_CAC") &
          subgroup %in% c("clean","below_threshold")]
checks$models <- check_columns(a$models,m,"readout C",c("model","subgroup"),fields = c("n","R2"),
                              tolerance = 1e-10,exact = "n")
d <- read("GST_library_ratios.tsv")[population == "all" & selector == "emseq" & context == "CAC" & role == "primary"]
# Check each ordinate, grouping, ordering and horizontal mean. The first
# adult preparation alone receives the diamond symbol.
placement <- function(fresh,table,mode,groups,tag) {
    table[,position := get(mode)]
    setorder(table,position,condition,batch,replicate)
    table[, `:=`(mean = mean(log2ratio),offset = (seq_len(.N)-1L)*.15/(.N-1L)-.075),by = .(position,condition)]
    table[, dot := match(position,groups)-1L + ifelse(condition == "ctrl",-.15,.15)+offset]
    table[, shape := ifelse(as.character(batch) == "250724","diamond","circle")]
    check_columns(fresh,table,tag,c("track","position"),
              fields = c("mean","offset","dot","shape","condition","batch","replicate","log2ratio"),
              tolerance = 1e-10,relative = 5.1e-9,exact = c("replicate","batch"))
}
checks$tiles <- placement(a$tiles,d,"stage",c("P12","P13","adult"),"readout D")
s <- read("motif_matched_libraries.tsv.gz")[role == "primary" & stage == "adult" & mark == "gst" &
                level %in% c("low","high") & subset == "main" & selector == "emseq_CAother"]
checks$points <- placement(b$points,s,"level",c("low","high"),"motif A")
# First render connected the two level centers without point offsets.
links <- b$points[,.(track,condition,position,first_x = x,final_x = dot,log2ratio)]
stopifnot(nrow(links) == 28L,all(links$first_x != links$final_x),all(links[,.N,by = track]$N == 2L))
write_precise(links,"verification/contacts/66u_motif_links.tsv")
intervals <- function(x,y,tag,key) check_columns(x,y,tag,key,
    fields = c("diff_log2ratio","ci95_low","ci95_high"),tolerance = 1e-10,relative = 5.1e-9)
tab <- read("motif_matched_contrasts.tsv")[level == "difference" & batch == "primary"]
ref <- tab[selector == "emseq_CAother" & subset == "main" & (mark == "gst" | (stage == "adult" & mark %in% c("ub","ac","atac")))]
checks$specific <- intervals(b$specificity,ref,"motif B",c("stage","mark"))
ref <- tab[stage == "adult" & mark == "gst" & ((selector == "emseq_CAother" &
      subset %in% c("main","exactGC","noCG","noRepeat","noGST_peak")) | (selector == "wgbs_CAother" & subset == "main"))]
checks$variant <- intervals(b$variants,ref,"motif C",c("subset","selector"))
ref <- read("fragment_contrasts.tsv")[assay == "motif" & group == "high_minus_low" & subset == "main" &
                    counting == "map30_unique" & stage == "adult" & batch == "primary"]
checks$fragments <- intervals(b$fragments,ref,"motif D","span")

closing <- read("spatial_GST_libraries.tsv")[assay == "atac" & group == "loss" & subset == "all"]
counts <- read("combined_contrasts.tsv")[assay == "ATAC" & group == "loss" & context == "CAC"]
chem <- data.table(zone = rep(c("core","flank"),each = 3L),mark = rep(c("5mCG","5hmCG","Modified CAC"),2L),
                   n = c(3782L,3782L,3781L,3782L,3782L,3782L),
    value = c(float32(c(closing$core_mc[1],closing$core_hmc[1])),counts[subset == "core",delta_locus],
              float32(c(closing$flank_mc[1],closing$flank_hmc[1])),counts[subset == "flank",delta_locus]))
checks$chem <- check_columns(c$chemistry,chem,"spatial A",c("mark","zone"),tolerance = 1e-11,relative = 5.1e-9,exact = "n")
stopifnot(identical(c$chemistry[mark != "Modified CAC",value],chem[mark != "Modified CAC",value]))
# Reproduce the initial missing-column error on that exact field set.
pandas <- reticulate::import("pandas",convert = FALSE)
data <- pandas$read_csv(file.path(old,"spatial_GST_libraries.tsv"),sep = "\t")
err <- tryCatch({data$sort_values(list("batch","replicate"));NA_character_},error = function(e) conditionMessage(e))
print(err)
stopifnot(grepl("KeyError: 'replicate'",err,fixed = TRUE),
          any(grepl("KeyError: 'replicate'",readLines("../investigations/noncg/logs/figures.log"),fixed = TRUE)))
y <- closing[role == "primary"]
y[, `:=`(replicate = as.integer(sub(".*_","",track)),log2ratio = log2(core/flank))]
checks$signal <- placement(c$signals,y,"stage",c("P12","P13","adult"),"spatial B")
y <- read("calibration_relative.tsv")[training == "other" & model %in% c("monotone","two_densities","chemistry","chem_ATAC","chem_all")]
checks$forecasts <- check_columns(c$forecasts,y,"spatial C","model",fields = c("observed","predicted"),tolerance = 1e-11)
y <- read("calibration_matched.tsv")[subset == "difference" & model != "two"]
checks$weights <- intervals(c$balanced,y,"spatial D","model")
write_comparisons(checks,"66u.tsv")
