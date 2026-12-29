source("verification/chromatin/discussion/check_display.R")

root <- "../reviews/opus_audit"
a <- fresh("seacr_assignment")
s <- read_source(file.path(root,"seacr_adult/results/class_summary.tsv"))
b <- s[,.(mark,sid,peak_file,assigned_run,n,identity_sd,runner_up_gap,
     best_matches=all_dup_exact,median_ratio=all_dup_median,verdict)]
# Exact calls, labels and counts. Allow 1e-12 for summing and
# computing SDs over 500-height log ratios in a different order.
compare_tables("97c17c_files",a[,names(b),with=FALSE],b,c("mark","sid","peak_file"),
               c("identity_sd","runner_up_gap","median_ratio"),atol=1e-12)
markers <- fresh("igg_marker")
r <- read_source(file.path(root,"igg_new/results/genotype_markers.tsv"))
old <- r[,.(track,group,core=bap1_core_sum,flank=bap1_flank_sum,ratio=bap1_core_flank_density_ratio)]
compare_tables("97c17c_igg",markers[,names(old),with=FALSE],old,"track","ratio",atol=1e-13)
y <- read_source(file.path(root,"igg_new/results/characterize_summary.tsv"))
compare_tables("97c17c_igg_names",fresh("igg_files")[,.(track,old_name)],y[,.(track,old_name=md5_identical_to)],"track")
print(markers[,.(lo=min(ratio),hi=max(ratio)),by=group])
stopifnot(all(a$verdict=="all_dup"),min(markers[group=="IgG",ratio])>max(markers[grepl("_mut",group),ratio]))
cells <- list(
 claim("A28","all sizes and duplicates retained","30",sum(a$verdict=="all_dup"),-1,"seacr_assignment.tsv","files",
     "12 H2AK119ub, 10 H3K27ac and 8 H3K27me3. Inference from peak heights and file identities."),
 claim("A28","IgG tracks with marker in observed mutant ranges","Neither",
   sum(markers[group=="IgG",ratio]<=max(markers[grepl("_mut",group),ratio])),-1,"igg_marker.tsv","tracks",
   "The historical labels do not establish a genotype contrast. Core signal argues against deletion in either. Individual animal identity is unverified.",target=0))
save_checks("97c17c",do.call(rbind,cells))

