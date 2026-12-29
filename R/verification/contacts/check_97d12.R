# Rscript verification/contacts/check_97d12.R from research/R
# Use exact displayed digits. Count each repeated statement separately.
source("verification/contacts/discussion_numbers.R")
tables <- "97_contact_discussion/tables"
quantities <- fread(file.path(tables,"meeting_values.tsv"))
values <- setNames(quantities$value,paste(quantities$topic,quantities$quantity,sep="."))
passages <- c(release_text(c(9,11,21,29)),html_text(c(18,19,20,25,26,36,37)))
gene <- function(...) paste0("gene.",c(...))
partner <- function(...) paste0("partner.",c(...))
distance <- function(...) paste0("distance.",c(...))
near <- function(...) paste0("near.",c(...))
counts <- c("hits","n","other_hits","other_n","log2OR","q")
detect <- function(group) paste0(group,".",c("weaker","selected","percent"))
declines <- paste0(c("P13_long","adult_long","P13_trans","adult_trans"),".decline_percent")
levels <- paste0(rep(c("P13_long","adult_long","P13_trans","adult_trans"),each=2),".",
                 c("control","mutant"))
claims <- list(
  release9_body=partner("F_same","F_other"),
  release9_end=partner("T_same","T_other"),
  release9_n1=gene("kb"),
  release9_n3=partner("rows","genes"),
  release9_n4=partner("threshold_fold","strict_F","strict_T","strict_genes"),
  release11_sub=distance("windows"),
  release11_take=c(distance("minimum_Mb"),declines),
  release11_n1=distance("screen_percent","all_bins","kb"),
  release11_n3=c(distance("minimum_Mb"),levels),
  release11_n4=near("both_stronger","stronger"),
  release11_n5=distance("minimum_two_sided"),
  release21_data2=paste0("annotation.",counts),
  release21_data3=paste0("full.",counts),
  release21_take="widths.threshold",
  release21_n2=paste0("widths.",c("tested","at_401","summit_bp","full_bp")),
  release21_n4="widths.comparisons",
  release29_data2=detect("control_only"),
  release29_data3=detect("mutant_only"),
  release29_data4=detect("both"),
  release29_data5=detect("all"),
  release29_take="all.percent",
  html18=gene("genes","share_percent","total_percent","kb","libraries","batch1_percent","batch2_percent"),
  html19=partner("rows","genes","F_same","F_other","T_same","T_other","strict_percent"),
  html20=paste0("references.",c("genes","raw","P12","granule","acetyl","external","lower","upper")),
  html25=c(distance("windows","kb","minimum_Mb"),declines,distance("minimum_two_sided")),
  html26=near("both_stronger","stronger","both_stronger","both_top","P13_pairs","enrichment_percent",
              "preference_percent","lower","upper","DNA_windows","points","DNA_lower","DNA_upper"),
  html36=paste0("panels.",c("finest","same_direction","hits","gains","other_hits","other_n")),
  html37=c("annotation.log2OR","annotation.q","full.log2OR","full.q",
           detect("all")[1:2],detect("control_only")[1:2],detect("mutant_only")[1:2],detect("both")[1:2]))
records <- compare_display(passages,claims,values)
write_precise(records,"verification/contacts/97d12_claims.tsv")
print(records[agree==FALSE])
if(any(!records$agree)) stop("Unexpected display discrepancy")
summary <- records[,.(claims=.N,agree=sum(agree)),by=.(slide=sub("_.*","",location))]
print(summary)
write_precise(summary,"verification/contacts/97d12.tsv")

# Phrased quantities, method details and source dates.
loop <- fread(file.path(tables,"loop_overlap.tsv"))[geometry!="live"]
limits <- fread(file.path(tables,"distance.tsv"))[band %in% c("long","trans")]
families <- fread(file.path(tables,"overlap_family.tsv"))
stopifnot(all(loop$chr_lo<0 & loop$chr_hi>0),all(loop$log2OR<0),
          all(families[, .N,by=.(mark,geometry)]$N==6),
          values[["widths.changed"]]==1,all(limits$separated),
          all(limits$controls==3 & limits$mutants==3),
          all(limits$control>1 & limits$mutant>1))
for (line in c("03:28 UTC","05:04 UTC","a million label shuffles","six tests per mark",
               "All three mutants","all four age and genotype","slide 11"))
  stopifnot(any(grepl(line,unlist(passages),fixed=TRUE)))
source_lines <- c(readLines(file.path(build,"science.mjs")),readLines(file.path(build,"interpretation.mjs")))
for (i in c(9,11,21,29)) for(note in release[[i]]$n)
  stopifnot(any(grepl(note,source_lines,fixed=TRUE)))
cat("All 20 speaker notes found in the build sources. The named export times are checked in 97d0811.\n")
