# 29_polycomb/four_groups.R
# Convert a split and fold into selection, baseline and held-out
# measurements. All sample identifiers here are one-based.
pair_ids <- function(text) as.integer(strsplit(text,",",fixed=TRUE)[[1L]])
group_features <- function(d,m,k,plan) {
  me1 <- pair_ids(plan$choose_m)
  selected_k_columns <- pair_ids(plan$choose_k)
  k_base <- pair_ids(plan$baseline_k_ids)
  k_check <- pair_ids(plan$verify_k)
  m_base <- plan$baseline_m_id
  m_check <- plan$verify_m
  stopifnot(identical(sort(c(me1,m_base,m_check)),1:4),
            identical(sort(c(selected_k_columns,k_base,k_check)),1:6))
  x <- data.table::copy(d)
  x[,assignment_control_m:=rowMeans(m[,1L,me1])]
  x[,selected_m:=rowMeans(m[,2L,me1])-assignment_control_m]
  x[,baseline_m:=m[,1L,m_base]]
  x[,checked_m:=m[,2L,m_check]-m[,1L,m_check]]
  x[,held_control_m:=m[,1L,m_check]]
  x[,selected_k:=rowMeans(k[,2L,selected_k_columns]-k[,1L,selected_k_columns])]
  x[,baseline_k:=rowMeans(k[,1L,k_base])]
  x[,checked_k:=rowMeans(k[,2L,k_check]-k[,1L,k_check])]
  x[,held_control_k:=rowMeans(k[,1L,k_check])]
  x[,selected_m_sq:=selected_m^2]
  x[,selected_k_sq:=selected_k^2]
  threshold_m <- median(x$selected_m)
  threshold_k <- median(x$selected_k)
  # Ties stay in the lower group. The high-M indicator has weight two
  # so the four labels follow low/low, low/high, high/low, high/high.
  x[,group:=2L*as.integer(selected_m>threshold_m)+as.integer(selected_k>threshold_k)]
  list(data=x,keys=cbind(plan,threshold_m=threshold_m,threshold_k=threshold_k))
}
