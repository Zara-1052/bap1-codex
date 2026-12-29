# Rscript verification/chromatin/check_22st.R from research/R
# Check the nine-distance release at 35ef0c8c. Use the same bounds as
# check_22ab.R and check_22jm.R before inspecting any residuals.
# Exact assignments, marginal counts and strata. Continuous values allow
# 2e-11 plus 2e-12 relative for double-precision logs and weighted sums.
# Expression means over seven libraries allow 1e-9 plus 2e-12 relative.
source("verification/chromatin/compare_tables.R")
source("22_ubiquitin/bin_annotations.R")
source("22_ubiquitin/composition_sensitivity.R")
root <- "22_ubiquitin/tables"
nine <- file.path(root,"historical/nine_bands")
later <- file.path(root,"sensitivity")
history <- "verification/chromatin/history"
old <- file.path(history,"nine")
saved <- file.path(history,"check_nine")
dir.create(saved,showWarnings=FALSE)
read_old <- function(name) fread(file.path(old,name),na.strings=c("", "NA"))

# The archived log preserves every chromosome's nine distances and
# six expression counts, while the array itself has since been replaced.
lines <- grep("^chr[0-9]+ dac ",readLines(file.path(old,"labels_extra.log")),value=TRUE)
stopifnot(length(lines)==19L)
chroms <- lapply(lines,function(line) {
  values <- as.integer(regmatches(line,gregexpr("[0-9]+",line))[[1L]])
  stopifnot(length(values)==16L)
  list(dist=data.table(chrom=paste0("chr",values[1]),dac=0:8,bins=values[2:10]),
       tier=data.table(chrom=paste0("chr",values[1]),tier=0:5,tierN=values[11:16]))
})
compare_tables("bands",fread(file.path(nine,"distance_by_chrom.tsv"))[,!"distance"],
               rbindlist(lapply(chroms,"[[","dist")),c("chrom","dac"),directory=saved)
compare_tables("tiers",fread(file.path(nine,"tier_by_chrom.tsv"))[,!"tierT"],
               rbindlist(lapply(chroms,"[[","tier")),c("chrom","tier"),directory=saved)

# The same sampling units and generator were used in the later check.
# Only the upper edges change. Compare the direct BED probes to the
# regrouped assignment for each sampled ID, preserving repeated bins.
draws <- fread("verification/chromatin/22b_direct_checks.tsv.gz")
edges <- c(500,1000,2000,5000,10000,20000,50000)
draws[,earlier:=pmin(dac_arr,8L)]
draws[,from_bed:=ifelse(any_ovl,0L,1L+findInterval(dmin,edges,left.open=TRUE))]
stopifnot(nrow(draws)==20000L,!anyDuplicated(draws$id),all(draws$earlier==draws$from_bed),
          all(draws$tierN_arr==draws$tierN_chk),all(draws$tierT_arr==draws$tierT_chk))
fwrite(draws,file.path(saved,"earlier_draws.tsv.gz"),sep="\t")
cat("All",nrow(draws),"reconstructed draws on the old definitions. No old draw file.\n")

# Recover *all* earlier count cells independently by mapping each of the
# 328,745 verified 22j rows to a shorter index. Lab and full observations
# are distinct and so are length, quality and duplicate policies.
later_counts <- fread(file.path(later,"variant_counts.tsv.gz"))
later_counts[scheme=="main",code:=code%%32L+32L*pmin(8L,(code%/%32L)%%12L)+288L*(code%/%384L)]
idx <- c("mapping","srr","variant","scheme","code")
expected <- later_counts[,.(count=sum(count)),by=idx]
calc <- fread(file.path(nine,"variant_counts.tsv.gz"))
compare_tables("counts",calc,expected,idx,directory=saved)
receipts <- rbindlist(lapply(list.files(old,"^count_variants_[123][.]log$",full.names=TRUE),
                             function(file) jsonlite::stream_in(file(file),verbose=FALSE)))
all_rows <- fread(file.path(later,"library_receipts.tsv"))
compare_tables("logged_libraries",all_rows[,names(receipts),with=FALSE],receipts,c("mapping","srr"),directory=saved)
for (grouping in list(c("mapping","srr","variant"),c("mapping","srr","variant","scheme"))) {
  totals <- fread(file.path(nine,"library_totals.tsv"))[,.(a=sum(total_nine),b=sum(total_twelve)),by=grouping]
  stopifnot(all(totals$a==totals$b))
}

# All 24 earlier result tables, including the unchanged expression, flank
# and quality-filter measurements. Integral fields are never approximated.
reports <- list()
verify <- function(name,x,keys,value=character(),atol=2e-11) {
  label <- paste0(name,".tsv")
  old_table <- read_old(label)
  if (name=="fullmm10_territory_crosstab_bp") setnames(old_table,1L,"lab")
  result <- compare_tables(name,x,old_table,keys,value,atol=atol,rtol=2e-12,directory=saved)
  reports[[name]] <<- data.table(file=label,rows=nrow(old_table),fields=ncol(old_table),
                                 maximum=max(result$max_abs_error),changed=sum(result$beyond))
}
for (kind in c("filters","distance","flank","matched","expression","fullmm10")) {
  folder <- if (kind %in% c("distance","matched","fullmm10")) nine else later
  key <- if (kind=="distance") c("exclusion","gene_set","distance") else c("setting","group")
  tab <- paste0(kind,"_date_effects")
  verify(tab,file.path(folder,paste0(tab,".tsv")),c(key,"date"),"log2_mut_ctrl")
  tab <- paste0(kind,"_summary")
  verify(tab,file.path(folder,paste0(tab,".tsv")),key,c("mean_over_dates","sd_over_dates","min_date","max_date"))
}
verify("gene_expression_tiers",file.path(root,"gene_expression_tiers.tsv"),
       c("chrom","start","end","name"),c("ctrl_norm","ctrl_tpm"),1e-9)
verify("fullmm10_territory_crosstab_bp",file.path(later,"fullmm10_territory_crosstab_bp.tsv"),"lab")
verify("library_receipts",all_rows,c("mapping","srr"))
extra <- list(distance_enrichment_by_genotype=c("exclusion","gene_set","date","genotype","distance"),
              expression_territory=c("ranking","group"),filters_library_shares=c("variant","srr"),
              flank_territory=c("flank_bp","class"),fullmm10_library_shares_split=c("mapping","srr"),
              fullmm10_territory="class",matched_notes="comparison",
              matched_territory_by_distance=c("class","distance"))
for (tag in names(extra)) {
  file <- paste0(tag,".tsv")
  source <- if (file.exists(file.path(nine,file))) nine else later
  original <- read_old(file)
  continuous <- setdiff(names(original)[vapply(original,is.numeric,TRUE)],
    c(extra[[tag]],"territory_bp","bp","readable_total","bp_full_labels",
      "bp_hidden_by_lab_mask","bp_lab_readable","bp_lab_labels"))
  verify(tag,file.path(source,file),extra[[tag]],continuous)
}

# Reproduce the earlier internal cross-check between the independent
# primary share calculation and the decoded nine-band estimator.
primary <- fread(file.path(root,"historical/date_effects.tsv"))[mark=="H2AK119ubLate"][order(date)]
classes <- setdiff(names(primary),c("date","mark","n_ctrl","n_mut"))
measured <- calc[scheme=="main" & mapping=="lab" & variant=="q30_dedup"]
measured[,lab:=code%%8L]
measured[,ovl:=(code%/%8L)%%4L]
main <- class_shares(measured)
overlays <- count_matrix(measured,overlay_names[measured$ovl+1L],overlay_names)
shares <- overlays[,2:4]/main$depth
colnames(shares) <- paste0("ov_",overlay_names[2:4])
meta <- fread(file.path(root,"library_key.tsv"),colClasses=list(character="date"))[
  stage=="adult" & mark=="ub",.(srr,date,genotype)]
values <- date_shifts(cbind(main$shares,shares),meta)
primary[,date:=as.character(date)]
stopifnot(identical(values$date,primary$date))
delta <- max(abs(as.matrix(values[,..classes])-as.matrix(primary[,..classes])))
internal <- data.table(check="q30_dedup main vs primary date_effects (H2AK119ubLate)",
                       max_abs_diff=delta,n_dates=nrow(values))
verify("validation",internal,"check","max_abs_diff",1e-12)
record <- rbindlist(reports)
print(record[which.max(maximum)])
stopifnot(setequal(record$file,list.files(old,pattern="[.]tsv$")),all(record$changed==0))
fwrite(record,file.path(saved,"all_tables.tsv"),sep="\t")
cat(nrow(record),"tables and",sum(record$rows),"rows verified\n")
