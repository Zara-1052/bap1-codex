# 29_position/scale_selection.R
# Recover one high and low position for the selected K36 scale.
# Compare positions to the original 1,451-gene selection on common
# IDs. Preserve the validation gap in its own measurement units.
source("29_position/position_scales.R")
select_extremes <- function(choice,d,original,scale,index,first_version=FALSE) {
  h <- choice$h
  l <- choice$l
  w <- choice$weight
  previous <- original[split==index-1L]
  old <- previous[match(d$id[h],gene)]
  high <- d$block[h]
  low <- d$block[l]
  stopifnot(identical(old$gene,d$id[h]),all(d$id[h]==d$id[l]))
  same_h <- old$high==high
  same_l <- old$low==low
  if (scale=="usual") stopifnot(all(same_h & same_l))
  selected <- data.table(id=d$id[h],high,low,weight=w,split=index-1L,method=scale,held_gap=choice$validation)
  held_values <- if (first_version) choice$validation else rounded_change(choice$validation)
  support <- cbind(method=scale,choice$choice$header,choice$info,
        same_high=sum(same_h),same_low=sum(same_l),same_pair=sum(same_h & same_l),
        selected_gap=sum(w*choice$gap),held=sum(w*choice$validation),held_fraction=sum(w*(held_values>0)))
  if (!first_version) support[,held_tie:=sum(w*(held_values==0))]
  list(pairs=selected,support=support)
}
