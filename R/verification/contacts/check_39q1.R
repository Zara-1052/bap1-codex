# Exact counts and calls. Scientific-notation coordinates and p-value
# labels use their actual source rounding. The independent spline
# approximation allows 1e-10 relative for solver and isotonic differences.
source("verification/contacts/trans_checks.R")
source("39_trans/significance.R")
folder <- file.path(out,"raw_fit")
paths <- file.path(outside,"results/fithic")
verification <- file.path(outside,"verify/results")
# The old review passed the seven-digit FitHiC labels through pandas'
# default decimal reader and a second TSV writer. Compare both the exact
# displayed labels and the exact values after this additional round trip.
reader <- reticulate::import("pandas",convert = FALSE)
io <- reticulate::import("io",convert = FALSE)
read_labels <- function(a,b,cols) {
    d <- copy(a)
    text <- paste0("p\tq\n",paste(sprintf("%.6e\t%.6e",a[[cols[1]]],a[[cols[2]]]),collapse="\n"))
    converted <- reader$read_csv(io$StringIO(text),sep="\t")
    prior <- fread(text = reticulate::py_to_r(converted$to_csv(sep="\t",index=FALSE)),na.strings = c("","NA"))
    stopifnot(nrow(prior) == nrow(d))
    for (k in 1:2) {
        x <- a[[cols[k]]]
        y <- prior[[k]]
        stopifnot(all(sprintf("%.6e",x)==sprintf("%.6e",y)),all(is.na(x)==is.na(y)))
        set(d,j=cols[k],value=y)
    }
    d
}
tests <- list()
checks <- list()
key <- c("chr1","mid1","chr2","mid2")
for (name in samples$id) {
    record <- samples[id == name]
    file <- function(suffix) fread(file.path(folder,paste0(name,"_",suffix,".tsv.gz")))
    pixels <- file("candidates")
    totals <- file("tests")
    counts <- file("counts")
    b <- readRDS(file.path(out,"prepared",paste0(name,".rds")))$bins
    # The reviewer renumbered the original bias vector after subsetting
    # to autosomes. Keep these IDs distinct from the original Cooler IDs.
    local <- cumsum(b$autosome)-1L
    comparison <- pixels[revised == TRUE,.(chr1,mid1,chr2,mid2,bin1 = local[bin1+1L],
                    bin2 = local[bin2+1L],count,p_file,q_file,bias1_file,bias2_file,
                    p_asrun_re = p,q_asrun_re)]
    prior <- fread(file.path(paths,paste0("anchor_pairs_",name,".tsv.gz")),na.strings = c("","NA"))
    tests[[name]] <- check_columns(read_labels(comparison,prior,c("p_file","q_file")),prior,paste(name,"review pixels"),key,fields = names(comparison),
          exact = c("bin1","bin2","count","p_file","q_file","bias1_file","bias2_file"),relative = 1e-12)
    initial <- fread(file.path(source_root(record$age,"raw"),paste0(record$group,"_100_sig_anchor_trans.csv")))
    expected <- pixels[initial_call == TRUE,.(chr1,fragmentMid1=mid1,chr2,fragmentMid2=mid2,
                      contactCount = count,`p-value`=p_file,`q-value`=q_file,bias1 = bias1_file,bias2 = bias2_file,
                      ExpCC = fifelse(missing==2L,printed_expected(totals$inter_sum/totals$inter_pairs),0),
                      ab1 = sprintf("('%s', %d)",chr1,mid1 %/% 100000L),
                      ab2 = sprintf("('%s', %d)",chr2,mid2 %/% 100000L))]
    tests[[paste(name,"initial")]] <- check_columns(read_labels(expected,initial,c("p-value","q-value")),initial,paste(name,"initial calls"),
                                     c("chr1","fragmentMid1","chr2","fragmentMid2"))
    earlier <- fread(file.path(verification,paste0("v2_",name,"_counts.tsv")))[model=="as_run"]
    fresh <- totals[,.(genome_inter_calls=finite_only,anchor_calls=finite_calls,lab_anchor_calls=revised,
                      min_count_called=finite_minimum)]
    tests[[paste(name,"finite")]] <- check_columns(fresh,earlier,paste(name,"finite only"),fields=names(fresh))
    extent <- fread(file.path(paths,paste0("summary_",name,".tsv")))
    fresh <- totals[,.(inter_pairs,inter_sum,p_rederive_compared = counts[which(p_file>0),sum(multiplicity)],
                      `anchor_sig_file_q<1e-3` = revised,
                      `anchor_sig_asrun_re_q<1e-3` = sum(comparison$q_asrun_re < .001,na.rm = TRUE),
                      `genome_sig_asrun_q<1e-3` = audit_001,
                      `genome_sig_asrun_q<0.05` = audit_05)]
    tests[[paste(name,"genome")]] <- check_columns(fresh,extent,paste(name,"raw summary"),fields=names(fresh))
    if (name=="adult_ctrl") {
        actual <- file("cis")
        stored <- fread(file.path(verification,"v10_spline_check.tsv.gz"))
        tests$approx <- check_columns(read_labels(actual,stored,c("p","q")),stored,"rounded versus full-precision spline",c("c1","m1","c2","m2"),
                              exact = c("n","p","q","b1","b2","exp"),relative = 1e-10)
    }
    selected <- pixels[anchor_call == TRUE]
    archive <- selected$p_file
    p <- contact_tail(selected$count,totals$inter_sum,1/totals$inter_pairs)
    relative <- abs(p[archive>0]/archive[archive>0]-1)
    discrepancy <- counts[which(p_file>0),max(abs(p/p_file-1))]
    stopifnot(max(relative) < 1e-5,all(p[archive==0] < 1e-300),
              all(selected$bias1_file == -1),all(selected$bias2_file == -1))
    checks[[name]] <- data.table(id = name, n = length(p),zeros = sum(archive==0),
                 minimum = min(selected$count),largest_q = max(selected$q_file),
                 maximum_difference = max(relative),maximum_all = discrepancy)
}
write_precise(rbindlist(checks),"verification/contacts/39q1_tails.tsv")
write_comparisons(tests,"39q1.tsv")
