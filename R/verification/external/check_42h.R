# Rscript verification/external/check_42h.R
# Independently isolate the original figure rows and sample pairs.
source("verification/external/estimates.R")
original <- function(name) read_tsv(file.path("../investigations/lineage/results",name))
plot_data <- function(tag) read_tsv(file.path("42_lineage/tables",paste0("figure_",tag,".tsv")))
m <- original("external_marker_matrix.tsv")
states <- m$tag
ref <- original("external_activity.tsv.gz")
loci <- ref$loci[match(states,ref$tag)]
tile <- data.frame(tag = states,state = rep(states,each=6), cpm = as.vector(as.matrix(m[-1])),
                   loci, x = rep(1:6,each=6), y = 1:6)
b <- original("chromatin_effects.tsv.gz")
target <- paste(states[c(3,5,6,4)],states[c(1,3,5,2)])
b <- subset(b,subset=="primary" & method=="ratio" & paste(numerator,denominator) %in% target &
              paste(age,mark) %in% c("P12 ac","adult ac","adult atac"))
d <- subset(original("evoc_effects.tsv.gz"),subset=="primary" & second=="none" & first %in% states)
center <- subset(d,zone=="core" & age=="adult")
spatial <- subset(d,zone=="core_minus_flank" & age %in% c("adult","P12") & mark=="hmc")
pools <- subset(original("evoc_libraries.tsv.gz"),subset=="primary" & zone=="core_minus_flank" &
                stage=="adult" & ref_type %in% states)
# The source sorted sample IDs independently in each arm. Confirm that
# this really corresponds to the same sex and collection batch.
ordered <- function(condition) {
  x <- pools[pools$condition == condition,]
  x[order(x$ref_type,x$sample_id,method="radix"),]
}
ctrl <- ordered("control")
mut <- ordered("mutant")
stopifnot(all(ctrl$sex==mut$sex),all(ctrl$batch==mut$batch))
pairs <- data.frame(ref_type = ctrl$ref_type,sex = ctrl$sex,batch = ctrl$batch,
                    control = ctrl$hmc,mutant = mut$hmc,difference = mut$hmc-ctrl$hmc)
ev <- rbind(compare_tables(plot_data("tile"),tile,"A",c("tag","state"),"cpm",rtol=5e-15),
  compare_estimates(plot_data("marks")[names(b)], b,"B",c("numerator","denominator","mark","age"),
                    effect_fields,2e-10,5.1e-10),
  compare_estimates(plot_data("center")[names(center)],center,"C",c("first","mark"),effect_fields,2e-10,5.1e-10),
  compare_estimates(plot_data("spatial")[names(spatial)],spatial,"D",c("first","age"),effect_fields,2e-10,5.1e-10),
  compare_tables(plot_data("adult_pairs")[names(pairs)],pairs,"D_pairs",c("ref_type","sex","batch"),
                 c("control","mutant","difference"),atol=1e-8))
save_comparison(ev,"verification/external/42h.tsv")
