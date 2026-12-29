# 89_kinetics/section_89d_overshoot.R
# Can high 5hmCG in adult mutants be consistent with slower modification loss?
# Unit is an equal-weight average of the four control assignments and two sexes.
# Inputs are 89b control and mutant means in endpoints.tsv.
# Outputs are 89_kinetics/tables/loss_example.tsv and loss_components.tsv.
# Working directory is research/R
# Rscript 89_kinetics/section_89d_overshoot.R

suppressPackageStartupMessages(library(dplyr))
source("89_kinetics/two_steps.R")
source("shared/precision.R")
tables <- "89_kinetics/tables"
endpoints <- read.delim(file.path(tables,"endpoints.tsv"))
inspect <- "at_least_20"

# 1. A straight line between the two control ages cannot reach an H level
# higher than both endpoints. T now counts only typed calls, M plus H.
loss <- endpoints %>%
  filter(direction=="loss",selection==inspect) %>%
  transmute(stage,M=mc,H=hmc,T=M+H,U=100-T,q=H/T)
print(loss)
composition <- endpoint_matrix(loss)
start <- composition["P12_ctrl", ]
end <- composition["adult_ctrl", ]
mutant <- composition["P12_mut", ]
adult <- composition["adult_mut", ]

# 2. Decompose the difference H = T q by adding the mean share times
# the total change and the mean total times the share change. Both terms
# are percentage points of all measured CpGs.
control_T <- 100-end[["U"]]
mutant_T <- 100-adult[["U"]]
control_q <- end[["H"]]/control_T
mutant_q <- adult[["H"]]/mutant_T
amount <- (mutant_T-control_T) * (mutant_q+control_q)/2
composition_change <- (mutant_q-control_q) * (mutant_T+control_T)/2
adult_H <- adult[["H"]] - end[["H"]]
stopifnot(abs(amount+composition_change-adult_H)<1e-7)
components <- data.frame(control_T,mutant_T,control_q,mutant_q,amount,composition_change,adult_H)
print(components)
write_precise(components,file.path(tables,"loss_components.tsv"))

# 3. Suppose the observed age change in total sets the fraction of
# normal progression. Does H change in the same proportion? Alternatively
# interpolate q, the H share of the typed total, using the same fraction.
normal_change <- control_T-(100-start[["U"]])
mutant_change <- mutant_T-(100-mutant[["U"]])
fraction <- mutant_change/normal_change
linear <- mutant[["H"]]+fraction*(end[["H"]]-start[["H"]])
q_at_P12 <- start[["H"]]/(100-start[["U"]])
q_in_mutant <- mutant[["H"]]/(100-mutant[["U"]])
share_line <- (q_in_mutant+fraction*(control_q-q_at_P12))*mutant_T
cat(sprintf("Linear change predicts %.4f%% H. Interpolating the share gives %.4f%%.\n",
            linear,share_line))

# 4. If M feeds H and H can be lost, H may peak before adulthood.
# Fit a from M(1) = M(0) exp(-a). Fit b by matching control H(1).
# The two controls determine both rates. Stop the mutant path at its
# observed adult T, then ask how close the predicted H came.
a <- log(start[["M"]]/end[["M"]])
H_gap <- function(b) chain(start[c("M","H","U")],a,b,t=1)[1,2]-end[["H"]]
b <- uniroot(H_gap,c(0,1e4),tol=1e-13)$root
model <- list(path="loss",first=a,second=b)
progress <- time_for_total(model,mutant,mutant_T)
prediction <- predict_steps(model,mutant,progress)[1, ]
stopifnot(abs(sum(prediction[c("M","H")])-mutant_T)<1e-7)
observed <- adult[["H"]]
example <- data.frame(selection=inspect,first=a,second=b,
  method=c("straight","share","two steps"),time=c(fraction,fraction,progress),
  typed_total=mutant_T,observed_H=observed,predicted_H=c(linear,share_line,prediction[["H"]]))
example$error_points <- example$observed_H-example$predicted_H
print(example)
write_precise(example,file.path(tables,"loss_example.tsv"))
cat("Saved example and decomposition in",tables,"\n")
