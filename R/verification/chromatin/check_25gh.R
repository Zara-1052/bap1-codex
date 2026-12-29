# Rscript verification/chromatin/check_25gh.R
# Recreate each original file boundary, including the tables that were
# reread at 6 and 5 significant digits. Require exact flags and blanks.
# Log2 of rounded ratios allows 1e-12 absolute for double reductions.
source("verification/chromatin/compare_printed.R")
root <- "25_assays/tables"
a <- "../investigations/ub_composition/other_assays/results"
d <- "../reviews/opus_audit/code_delegates_2/results"
ref <- function(k) file.path(a,paste0(k,".tsv"))
current <- function(k) fread(file.path(root,paste0(k,".tsv")),na.strings="NA",integer64="double")
snr <- current("excess/snr_diagnostic")[release=="reported",!c("release")]
compare_printed("25g_snr",snr,ref("snr_diagnostic"),c("assay","unit","unit_type"),"%.5g",
                exact=c("n_ctrl","n_mut"))
compare_printed("25g_area",current("excess/cell_territory"),ref("class_overlay_territory"),
                c("class","overlay"),"%.6g","territory_share")
detail <- current("excess/signal_fraction_pairs")
cell <- detail[grepl("__",quantity)]
paired <- dcast(cell,assay+pair+closure_me3_only~quantity,value.var=c("raw","ctrl"),sep="::")
setnames(paired,sub("^ctrl::","ctrl_share__",sub("^raw::","",names(paired))))
compare_printed("25g_joint",paired,ref("class_overlay_pair_effects"),c("assay","pair"),"%.5g")
signal <- current("excess/cell_diagnostic_reported")
signal <- dcast(signal,assay+pair+R_quiet~quantity,value.var=c("raw","e_ctrl","adj"),sep="__")
compare_printed("25g_cell_snr",signal,ref("class_overlay_snr"),c("assay","pair"),"%.5g")
compare_printed("25g_hox",current("excess/hox_library_shares"),ref("hox_library_shares"),
                c("assay","sample"),"%.6g",c("s_hox","e_hox"))
compare_printed("25g_hox_pairs",current("excess/hox_pair_effects"),ref("hox_pair_effects"),
                c("assay","pair"),"%.5g")
extra <- current("pairs/hox_check")
extra[,c("assay2","unit"):=list(assay,pair)]
compare_tables("25h_check",extra,"../investigations/ub_composition/results/hox_snr_check.tsv",
               c("assay","pair"),"adj_hox",1e-12)
pt <- current("pairs/pair_table")[release=="reported",!c("release","primary")]
compare_printed("25h_table",pt,ref("pair_table"),c("assay","route","unit"),"%.5g")
key <- current("pairs/key_numbers")[release=="reported" & cohort=="all",!c("release","cohort")]
compare_printed("25h_key",key,ref("key_numbers"),c("assay","route","quantity"),"%.4g",
                exact=c("n_negative","n_units"))
compare_printed("25h_points",current("pairs/share_change_pp")[release=="reported" & group=="all",
                   !c("release","group")],ref("share_change_pp"),c("assay","class"),"%.4g")
compare_printed("25h_by_date",current("pairs/hox_date_effects")[version=="reported",!c("version")],
               ref("hox_date_effects"),c("assay","date"),"%.4g","hox_log2_share_ratio")
compare_printed("25h_dilution",current("pairs/dilution_check")[release=="reported",!c("release")],
                ref("dilution_check"),"class","%.4g")
# Independent recount: retain both R ratios and all ungated effects.
take <- detail[!grepl("_readable$|^hoxspan$|^hoxgene$",quantity)]
recount <- dcast(take,assay+pair+R_quiet+closure_me3_only~quantity,value.var=c("raw","e_ctrl","adj"),sep="::")
compare_printed("25g_recount",recount,file.path(d,"recount_pair_effects.tsv"),c("assay","pair"),"%.6g")
# The published comparison selected only values present in the old table.
# Reconstruct that selection without filtering on any reference answer.
class_keys <- c("quiet_inter","quiet_genic","quiet","flank","ub_other","active","bivalent",
                "me3_only","ov_up","ov_down","hox")
compared <- c(class_keys,"R_quiet",paste0("adj_",c("me3_only","active","bivalent","ub_other","ov_up","ov_down","hox")),
              "closure_me3_only")
original <- melt(pt[route=="pairs"],id.vars=c("assay","unit"),measure.vars=compared,
                 variable.name="quantity",value.name="original",variable.factor=FALSE)
setnames(original,"unit","pair")
original[,measurement:=fcase(quantity %in% class_keys,paste0("raw::",quantity),
    startsWith(quantity,"adj_"),sub("adj_","adj::",quantity),default=quantity)]
original[,source:="pair_table"]
other <- melt(signal,id.vars=c("assay","pair"),measure.vars=grep("^(e_ctrl|adj|raw)__",names(signal),value=TRUE),
              variable.name="quantity",value.name="original",variable.factor=FALSE)
other[,measurement:=sub("__","::",quantity,fixed=TRUE)]
other[,source:="class_overlay_snr"]
chosen <- rbind(original,other,use.names=TRUE)[!is.na(original)]
chosen[,original:=as.numeric(sprintf("%.5g",original))]
recomputed <- melt(recount,id.vars=c("assay","pair"),variable.name="measurement",value.name="recount",variable.factor=FALSE)
test <- merge(chosen,recomputed,by=c("assay","pair","measurement"),all.x=TRUE)
test[,absdiff:=abs(original-recount)]
stopifnot(nrow(test)==nrow(chosen),all(test$absdiff<=.001))
# Subtracting almost identical quantities at ~1e-14 relative can affect
# the last digit in a printed residual. Compare to the unrounded values
# with a half-unit in the original sixth significant digit plus 1e-12.
reference <- fread(file.path(d,"recount_vs_original.tsv"))
columns <- c("source","assay","pair","quantity")
setorderv(test,columns)
setorderv(reference,columns)
for(q in c("recount","absdiff","original")) {
  archived <- reference[[q]]
  limit <- ifelse(archived==0,0,0.5*10^(floor(log10(abs(archived)))-5))+1e-12
  stopifnot(all(abs(test[[q]]-archived)<=limit))
}
stopifnot(identical(test[,..columns],reference[,..columns]))
fwrite(test,"verification/chromatin/25g_recount_vs_original.tsv",sep="\t")
cat(nrow(test),"recount comparisons. Maximum between original and recount",max(test$absdiff),"\n")
