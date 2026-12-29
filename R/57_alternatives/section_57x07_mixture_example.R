# 57_alternatives/section_57x07_mixture_example.R
# Can a changing mixture exactly reproduce the aggregate strand percentages?
# Unit: the two mean fractions at strong-A gain sites in each control and mutant pool.
# Inputs: 57a EM data, 57c design and 57x01 selected rows.
# Outputs: 57_alternatives/tables/mixture_examples.tsv and aggregate_fractions.tsv.
# Working directory: research/R
# Rscript 57_alternatives/section_57x07_mixture_example.R

source("57_alternatives/pool_assignments.R")
em <- em_panel()
scores <- readRDS(file.path(em_tables,"design.rds"))
rows <- readRDS(file.path(review_folder,"selected.rds"))

# 1. Orient each dyad using the enzyme score. Average over dyads first,
# then average the eight assignments with equal weight.
means <- do.call(rbind,lapply(rownames(assignments),function(id) {
  i <- rows[[id]]
  j <- assignments[id,"j"]
  z <- oriented_calls(em$percent/100,i,sign(scores[i,"A"]),j,j+4L)
  data.frame(pair=assignments[id,"pair"],screen=assignments[id,"screen"],sites=length(i),t(colMeans(z)))
}))
print(means)
write_precise(means,file.path(review_folder,"aggregate_fractions.tsv"))
aggregate <- colMeans(means[c("CF","CU","MF","MU")])
print(aggregate)

# 2. The low and high states have the same odds ratio as the observed
# control average. Vary their separation until their weighted average
# on the favored strand also reaches the observed mutant value.
construct_states <- function(f,u,y,v) {
  theta <- (f/(1-f))/(u/(1-u))
  preferred <- function(x) theta*x/(1+(theta-1)*x)
  weights <- c(1-v,v)
  other <- function(a) c(v*(1-a),v+(1-v)*a)
  error <- function(a) sum(weights*preferred(other(a)))-y
  separation <- uniroot(error,c(0,1),tol=1e-14)$root
  p <- other(separation)
  q <- preferred(p)
  stopifnot(min(p)>0,max(p)<1,abs(sum(weights*p)-v)<1e-11,abs(sum(weights*q)-y)<1e-11,
            max(abs((q/(1-q))/(p/(1-p))-theta))<1e-11)
  # An alternative construction mixes three states. Neither example
  # asserts the inferred fractions are cell abundances in these mice.
  unchanged <- (y-v)/(f-u)
  all <- v-unchanged*u
  none <- 1-unchanged-all
  stopifnot(min(unchanged,all,none)>0,max(abs(unchanged*c(f,u)+all-c(y,v)))<1e-11)
  data.frame(ctrl_F=f,ctrl_U=u,mut_F=y,mut_U=v,conditional_OR=theta,
     mix_prob_low=weights[1],low_F=q[1],low_U=p[1],mix_prob_high=weights[2],high_F=q[2],high_U=p[2],
     unchanged,fully_modified=all,unmodified=none)
}
example <- construct_states(aggregate[1],aggregate[2],aggregate[3],aggregate[4])
print(example)
per_pair <- do.call(rbind,Map(construct_states,means$CF,means$CU,means$MF,means$MU))
examples <- rbind(data.frame(means[c("pair","screen")],per_pair),
                  data.frame(pair="average",screen="both",example))
write_precise(examples,file.path(review_folder,"mixture_examples.tsv"))
cat("Saved",nrow(examples),"mixture constructions in",review_folder,"\n")
