# 29_shipman/reference_contrasts.R
# Compare IP1 to the mean of input1 and input2, using a fixed set of
# templates and the left-central-base midpoint. The three missing full
# alignments cannot be replaced with other biological samples.
source("29_shipman/input_profiles.R")
paired_signal <- function(counts,rows,rule) {
  read_three <- function(reference) {
    x <- sampled_counts(counts,rows,"input",rule,reference,1:2)
    y <- sampled_counts(counts,rows,"H3K36me3",rule,reference,1L)
    cbind(x,y)
  }
  # The first six columns supply the original six-library contrast.
  # The final three represent the same draws as the first three.
  cbind(read_three("hard"),sampled_counts(counts,rows,"input",rule,"hard",3L),
        sampled_counts(counts,rows,"H3K36me3",rule,"hard",2:3),read_three("full"))
}
three_sample_contrast <- function(ratios) {
  values <- ratios$log2_ratio
  omitted <- ratios$omitted
  old <- values[1:3]
  new <- values[7:9]
  old_omit <- omitted[,1:3,drop=FALSE]
  new_omit <- omitted[,7:9,drop=FALSE]
  estimate <- function(z,d) {
    value <- z[3L]-mean(z[1:2])
    drop <- d[,3L]-rowMeans(d[,1:2,drop=FALSE])
    width <- chromosome_limit(drop)
    data.table(input_1=z[1L],input_2=z[2L],ip_1=z[3L],estimate=value,
               chr_low=value-width,chr_high=value+width)
  }
  rbindlist(list(hard=estimate(old,old_omit),full=estimate(new,new_omit),
              change=estimate(new-old,new_omit-old_omit)),idcol="index")
}
