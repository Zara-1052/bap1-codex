# verification/rna/check_69at10.R
# Rscript verification/rna/check_69at10.R from research/R in mariner_env
source("shared/precision.R")
out <- "69_age_transfer/tables"
proof <- "verification/rna"
source <- read.delim(file.path(proof,"69at09_rounding.tsv"))
current <- read.delim(file.path(out,"rounded_estimates.tsv"))
stopifnot(identical(current$metric,source$metric),all(current$two_decimals==source$direct),
          all(source$changed_sign==FALSE),all(abs(abs(source$difference)-.01)<1e-12))
controls <- read.delim(file.path(out,"component_rounding.tsv"))
stopifnot(controls$display[1]==controls$display[2],controls$display[1]==current$two_decimals[5],
          controls$display[3]==source$written[5])
report <- data.frame(current[c("document","line","metric")],
  reported=sprintf("%.2f",source$written),single_round=sprintf("%.2f",current$two_decimals),
  change=sprintf("%+.2f",source$difference),changed_sign=source$changed_sign,
  after_3dp_half_up=current$two_step_half_up==source$written,
  after_3dp_half_even=current$two_step_half_even==source$written)
print(report)
write_precise(report,file.path(proof,"69at10.tsv"))
