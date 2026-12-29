# 97_explanations/section_97ex18_illustrative_marginals.R
# Which quantities are determined by strand averages or a chemical share?
# Unit    Invented percentages and counts in worked examples, not lab data.
# Inputs  Hypothetical inputs in astra-introduction.md lines 180–185 and
#         astra-interpretation.md lines 11–23, 178–202, 216–226 and 240–271.
# Outputs 97_explanations/tables/example_{duplex,amount,product,strands,
#         configurations,bounds}.tsv.
# From research/R in mariner_env run   Rscript 97_explanations/section_97ex18_illustrative_marginals.R

source("shared/precision.R")
out <- "97_explanations/tables"
forward <- "ATCGGA"
counts <- data.frame(group=c("control","mutant"),cytosines=100L,M=c(30L,39L),H=c(10L,11L))
shares <- data.frame(state=c("first","second"),typed_pct=c(60,75),share_pct=c(30,23))
sides <- data.frame(state=c("control","lower mean","higher mean"),
        favored=c(68,57,71),opposite=c(60,53,67))
marginal_F <- 60
marginal_O <- 40
cat("Illustrative inputs only. No new biological observations.\n")

# 1. Read both sides in the same direction. This six-base example
# explains orientation. The measured strand models required eight
# bases, so it cannot supply a score in that analysis.
other <- chartr("ACGT","TGCA",forward)
reverse <- paste(rev(strsplit(other,"",fixed=TRUE)[[1]]),collapse="")
duplex <- data.frame(forward_5_to_3=forward,partner_3_to_5=other,partner_5_to_3=reverse)
print(duplex)
write_precise(duplex,file.path(out,"example_duplex.tsv"))

# 2. Count H among all cytosines, then among typed modifications.
# Raising H by one count can coincide with a smaller share. There
# are no untyped modifications in this illustrative table.
counts$typed <- counts$M+counts$H
counts$H_pct <- 100*counts$H/counts$cytosines
counts$share_pct <- 100*counts$H/counts$typed
shares$H_pct <- shares$typed_pct*shares$share_pct/100
print(counts)
print(shares)
write_precise(counts,file.path(out,"example_amount.tsv"))
write_precise(shares,file.path(out,"example_product.tsv"))

# 3. At fixed mean p, the larger strand cannot exceed 100 and the
# smaller cannot go below zero. Thus the largest absolute gap is
# twice the smaller of p and 100-p. A mean does not determine a gap.
sides$mean_pct <- (sides$favored+sides$opposite)/2
sides$gap_points <- sides$favored-sides$opposite
sides$largest_gap <- 2*pmin(sides$mean_pct,100-sides$mean_pct)
stopifnot(all(abs(sides$gap_points)<=sides$largest_gap))
print(sides)
write_precise(sides,file.path(out,"example_strands.tsv"))

# 4. Assume both margins sample the same duplex population without
# bias. Let b denote the percentage with both sides modified. Each
# of the four cell counts must remain nonnegative. At the endpoints
# we recover both tables in the interpretation note.
b_min <- max(0,marginal_F+marginal_O-100)
b_max <- min(marginal_F,marginal_O)
b <- c(b_max,b_min)
molecules <- data.frame(population=c("A","B"),both=b,favored_only=marginal_F-b,
                opposite_only=marginal_O-b,neither=100-marginal_F-marginal_O+b)
molecules$asymmetric <- molecules$favored_only+molecules$opposite_only
molecules$favored <- molecules$both+molecules$favored_only
molecules$opposite <- molecules$both+molecules$opposite_only
molecules$gap <- molecules$favored_only-molecules$opposite_only
stopifnot(all(molecules$gap==molecules$favored-molecules$opposite),
   all(rowSums(molecules[2:5])==100),all(molecules$asymmetric>=abs(molecules$gap)))
bounds <- data.frame(favored=marginal_F,opposite=marginal_O,min_both=b_min,max_both=b_max,
      lower=abs(marginal_F-marginal_O),upper=marginal_F+marginal_O-2*b_min)
print(molecules)
print(bounds)
write_precise(molecules,file.path(out,"example_configurations.tsv"))
write_precise(bounds,file.path(out,"example_bounds.tsv"))
cat("Saved hypothetical examples under",out,"\n")
