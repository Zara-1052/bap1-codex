# 67_snp_blocks/review_maps.R
# Each megabase has the same row in every raw count matrix.
# Keep the historical bin number (zero-based) explicit on each join.
read_review <- function(path) read.delim(path,na.strings=c("NA",""),check.names=FALSE)
mb_key <- function(d) paste(d$chrom,d$mb,sep=":")
join_map <- function(target,source) {
  if (anyDuplicated(mb_key(source))) stop("Repeated chromosome / Mb")
  source[match(mb_key(target),mb_key(source)),,drop=FALSE]
}
map_digits <- function(x,k) {
  for (name in names(x)[vapply(x,is.double,TRUE)]) x[[name]] <- round(x[[name]]*10^k)/10^k
  x
}
# Return one log2 mutant/control measurement per megabase and collection
# date, centering each date by its pooled genome-wide shift. The
# half-count is used locally but does not enter the centering term.
centered_map <- function(mark,counts,metadata,totals) {
  rows <- metadata[metadata$mark==mark,]
  values <- list()
  for (day in sort(unique(rows$date))) {
    samples <- rows[rows$date==day,]
    cases <- samples$srr[samples$genotype=="mut"]
    controls <- samples$srr[samples$genotype=="ctrl"]
    if (!length(cases) || !length(controls)) next
    mutant <- rowSums(counts[,cases,drop=FALSE])
    control <- rowSums(counts[,controls,drop=FALSE])
    n_mut <- sum(totals[cases])
    n_ctrl <- sum(totals[controls])
    shift <- log2((sum(mutant)/n_mut)/(sum(control)/n_ctrl))
    values[[day]] <- log2(((mutant+.5)/n_mut)/((control+.5)/n_ctrl))-shift
  }
  do.call(cbind,values)
}
# The follow-up used the earlier investigator's excluded map, entered
# through the published regional table. Sort by chromosome and position
# for its rank and tie calculations rather than by assay input order.
investigator_map <- function(marks,mark) {
  rows <- marks[marks$mark==mark & marks$quiet_bp>=200000,]
  keys <- unique(rows[c("chrom","mb")])
  keys <- keys[order(keys$chrom,keys$mb,method="radix"),]
  for (day in sort(unique(rows$date))) {
    keys[[day]] <- join_map(keys,rows[rows$date==day,])$lr
  }
  keys
}
map_cor <- function(a,b) cor(a,b,use="complete.obs",method="pearson")
