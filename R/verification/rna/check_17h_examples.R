# From research/R run   Rscript verification/rna/check_17h_examples.R
# The implementation_checks.py decile example is synthetic.
source("17_introns/public_windows.R")
annotation <- data.frame(gid = "A",decile = c(0L,1L,8L),length = c(1000L,2000L,3000L),
                         GeneID = c("A_0","A_1","A_8"))
counts <- cbind(ctrl1 = c(3,6,7),ctrl2 = c(4,8,10),kd1 = c(5,10,13),kd2 = c(6,12,16))
rownames(counts) <- annotation$GeneID
first <- sum_tenths(annotation,counts,"A",0:2)
last <- sum_tenths(annotation,counts,"A",7:9)
stopifnot(first$counts["A","ctrl1"] == 9,first$bp[1] == 3000,last$counts["A","kd2"] == 16,last$bp[1] == 3000)
shift <- arm_comparison(1:3,0:2)
stopifnot(shift$effect == 1,shift$ci_low < 1,shift$ci_high > 1)
print(shift)
# On actual shared controls check cancellation independently from formula.
group <- read.delim("16_external_rna/stages/fans_confirmed/public_contrast_membership.tsv")
a <- sample_groups(group,"etv1")
b <- sample_groups(group,"top1_2b")
measurements <- subset(read.delim("16_external_rna/stages/fans_confirmed/gradient_control_library_scores.tsv"),
                       population == "external_parent_main" & variant == "sense")
score <- setNames(measurements$ratio_score,measurements$accession)
direct <- shared_difference(score,score,a,b)
coefficient <- (names(score) %in% a$treated)-(names(score) %in% a$control)-
               (names(score) %in% b$treated)+(names(score) %in% b$control)
stopifnot(all(coefficient[names(score) %in% intersect(a$control,b$control)] == 0L),
          abs(sum(score*coefficient/6)-direct$effect) < 1e-12)
pieces <- split(score,measurements$group)[c("Etv1_KD","Top1_2b_KD","Etv_control_only","Top_control_only")]
v <- vapply(pieces,var,numeric(1))*lengths(pieces)/36
df <- sum(v)^2/sum(v^2/(lengths(pieces)-1))
stopifnot(abs(direct$welch_df-df) < 1e-12,abs(direct$ci_high-direct$effect-qt(.975,df)*sqrt(sum(v))) < 1e-12)
print(direct)
