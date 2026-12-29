# 28_redteam/gain_window.R
# A recorded BED end is one base past the last included position.
# The archived 1 kb sensitivity included the bin at end+1000 itself.
# Hold this rule fixed for a start-only comparison. Separately apply
# the literal ±1 kb expansion to the restored workbook interval.
gain_window <- Sys.getenv("BAP1_GAIN_END","historical")
stopifnot(gain_window %in% c("historical","half_open"))
if (gain_window=="half_open" && !workbook_start)
  stop("Set BAP1_PEAK_START=workbook to use literal intervals")
gain_results <- if (gain_window=="historical") peak_result_dir("28_redteam") else
  peak_result_dir("28_redteam_half_open")
