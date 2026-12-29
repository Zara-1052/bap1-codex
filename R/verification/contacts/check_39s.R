# Each saved identity, called pair and pooled-count threshold is exact.
# The independent 100 kb trans normalization combines many millions of
# products. Compare unrounded ratios at 1e-10 absolute and relative.
source("verification/contacts/trans_checks.R")
prior <- file.path(outside,"verify/results")
tests <- list()
all <- fread(file.path(out,"pooled_pixels.tsv.gz"))[valid==TRUE]
tests$pairs <- check_columns(all,fread(file.path(prior,"v4_ring_anchor_pixels.tsv.gz")),
              "all measured adult pairs",c("i","j"),exact=c("c_ctrl","c_mut","pooled"),
              tolerance=1e-10,relative=1e-10)
rounded <- function(d) {
    for (field in c("frac_weakened","median_log2","log2_sum_OE","raw_share_ctrl","depth_share_ctrl")) {
        if (field %in% names(d)) set(d,j=field,value=round(d[[field]],if (grepl("share",field)) 4L else 3L))
    }
    d
}
tests$thresholds <- check_columns(rounded(fread(file.path(out,"pooled_thresholds.tsv"))),
              fread(file.path(prior,"v4_symmetric_selection.tsv")),"pooled thresholds","pooled_min")
earlier <- fread(file.path(out,"ring_pairs.tsv.gz"))[age=="adult" & policy=="q_file" & valid==TRUE]
tests$cutoff <- check_columns(all[c_ctrl>=12 | c_mut>=12,.(bin1=i,bin2=j,log2)],
                earlier,"either count over eleven",c("bin1","bin2"),fields="log2",tolerance=1e-10)
tests$both <- check_columns(all[c_ctrl>=12 & c_mut>=12,.(bin1=i,bin2=j,log2)],
                earlier[origin=="both"],"both counts over eleven",c("bin1","bin2"),fields="log2",tolerance=1e-10)
baseline <- fread(file.path(out,"baseline_estimates.tsv"))
tests$baseline <- check_columns(rounded(baseline[mask=="masked"]),fread(file.path(prior,"v11_baseline_nonanchor.tsv")),
                                 "pooled non-anchor comparison",c("set","pooled_min"))
high <- fread(file.path(out,"baseline_by_chunk.tsv"))
log <- readLines(file.path(outside,"verify/logs/v11_baseline_nonanchor.log"))
stopifnot(identical(as.integer(sub("^.*pixels ","",log[1:2])),c(sum(high$ctrl_high),sum(high$mut_high))))
quality <- fread(file.path(out,"replicate_qc.tsv"))
tests$qc <- check_columns(quality,fread(file.path(outside,"results/replicate_qc.tsv")),
                 "all libraries",c("timepoint","library"),exact=c("total_contacts","autosomal_cis","autosomal_trans"),
                 tolerance=1e-15)
actual <- fread(file.path(out,"per_animal.tsv"))
tests$individual <- check_columns(actual,fread(file.path(prior,"v6_replicate_direction.tsv")),
                 "adult replicate values",c("lib","geno","pooled_min"),exact=c("n","trans_raw"),
                 tolerance=1e-10,relative=1e-10)
effects <- fread(file.path(out,"library_effects.tsv"))
stopifnot(all(effects$n_lower==9L),all(effects$one_sided==1/20),all(effects$two_sided==2/20))
log <- readLines(file.path(outside,"verify/logs/v6_replicate_direction.log"))
observed <- as.numeric(sub("^.*ctrl\\) ([-0-9.]+);.*","\\1",grep("^t>=",log,value=TRUE)))
stopifnot(length(observed)==3L,all(round(effects$log2_ratio,3L)==observed))
headers <- fread(file.path(out,"hic_sources.tsv"))
attributes <- fread(file.path(out,"hic_attributes.tsv"))
vectors <- fread(file.path(out,"hic_vectors.tsv.gz"))
text <- readLines(file.path(outside,"logs/hic_header_attrs.log"))
for (sample_id in headers$id) {
    row <- headers[id==sample_id]
    stored <- setdiff(strawr::readHicNormTypes(row$file),"NONE")
    if (row$version>=9) stopifnot(setequal(stored,vectors[id==sample_id,unique(name)]))
    if (!endsWith(row$library,"_merged")) next
    i <- match(paste("==",row$file),text)
    stopifnot(!is.na(i),row$types=="KR",!row$has_statistics,
              text[i+1L]==sprintf(" version %d genome %s nAttributes %d",row$version,row$genome,row$attributes),
              grepl(paste0(row$vectors," entries"),text[i+4L],fixed=TRUE))
    d <- attributes[id==sample_id]
    stopifnot(setequal(text[i+2:3],sprintf("  [%s] %s",d$attribute,d$value)))
}
write_comparisons(tests,"39s.tsv")
