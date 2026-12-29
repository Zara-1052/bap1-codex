# 29_visibility/section_29v08_mask_weights.R
# How much concealed sequence belongs to each previously defined comparison arm?
# Unit    one enrolled summit, one oriented side or one gene region with two arm weights
# Inputs  29w03 unit table, 29h timing, 29_joint, 29s flank assignments and 29gt gene projections
# Outputs 29_visibility/tables/ mask_weights.tsv.gz, mask_weighted_hidden.tsv and mask_draws.tsv
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v08_mask_weights.R

library(data.table)
setDTthreads(1L)
source("29_sides/shared_contrasts.R")
source("29_visibility/fragment_visibility.R")
units <- fread(file.path(window_path,"mask_units.tsv.gz"))
units[,row:=.I]
summits <- "29_timing/tables/timing_weights.tsv.gz"
joint_path <- "29_joint/tables"
gene_path <- "29_gene_timing/tables"

# 29v08.1  Keep only sites in each original comparison ----
# The primary K36 contrast includes enrolled zero weights. A
# missing key denotes a site outside that particular comparison.
# The earlier calculation added the absent sites with zero mass,
# affecting which chromosomes could be drawn (29v08b).
center <- units[panel=="summit"]
timing <- fread(summits)[rule %in% c("base","balance_A","balance_B","balance_all")]
primary <- timing[population=="primary" & rule=="base"]
excluded <- center[!primary,on=c(key="landmark")]
print(excluded[1:3])
summit_weights <- function(z,model) {
  stopifnot(!anyDuplicated(z$landmark),all(z$landmark %in% center$key))
  enrolled <- center[key %in% z$landmark]
  i <- match(enrolled$key,z$landmark)
  enrolled[,.(family="summit",model,area="center",row,upper=z$upper[i],lower=z$lower[i])]
}
first <- summit_weights(primary,"primary_base")
print(first[1:4])
timing_sets <- split(timing,by=c("population","rule"),sorted=TRUE)
between <- rbindlist(lapply(timing_sets,function(z)
   summit_weights(z,paste(z$population[1],z$rule[1],sep="_"))))
joint <- fread(file.path(joint_path,"joint_weights_all.tsv.gz"))[test=="combined" & mode=="loc"]
extremes <- summit_weights(joint[,.(landmark,upper=w_high,lower=w_low)],"joint_loc")
sites <- fread(file.path(joint_path,"joint_sites_all.tsv.gz"),select=c("landmark","relative_new"))
acquired <- summit_weights(sites[,.(landmark,upper=relative_new/sum(relative_new),
                         lower=(!relative_new)/sum(!relative_new))],"acquired")
stopifnot(nrow(sites)==4752L,sum(sites$relative_new)==54L)

# 29v08.2  Stack opposite sides in identical site order ----
# The lower side uses the reverse weight of the upper side. Left
# and right each carry half a unit across the corresponding sites.
sides <- fixed_sides(extra=TRUE)
side_types <- c("complete","extended","within_gene","nonoverlap","full","raw")
side_comparison <- function(z) {
  type <- z$scope[1L]
  if (!type %in% side_types) return(NULL)
  band <- z$region[1L]
  left <- units[panel=="left" & region==band & key %in% z$landmark]
  right <- units[panel=="right" & region==band & key %in% z$landmark]
  stopifnot(identical(left$key,right$key),identical(left$chrom,right$chrom),nrow(z)==nrow(left),
       abs(sum(z$left)-.5)<1e-10,abs(sum(z$right)-.5)<1e-10)
  i <- match(left$key,z$landmark)
  data.table(family="sides",model=type,area=band,row=c(left$row,right$row),
       upper=c(z$left[i],z$right[i]),lower=c(z$right[i],z$left[i]))
}
flanks <- rbindlist(lapply(sides,side_comparison))

# 29v08.3  Carry the gene assignment to its three measurement regions ----
projected <- fread(file.path(gene_path,"gene_cross_weights.tsv.gz"))[scheme=="projection"]
map <- fread(file.path(gene_path,"gene_location_sites.tsv.gz"),select=c("landmark","id10","ensembl"))
key <- map[match(projected$landmark,landmark)]
stopifnot(all(key$id10==projected$id10),nrow(key)==701L,!anyDuplicated(key$ensembl))
genes <- units[panel=="gene" & region %in% c("local","tss","interior")]
i <- match(genes$key,key$ensembl)
stopifnot(!anyNA(i),all(genes[,.N,by=region]$N==nrow(key)))
local <- genes[,.(family="gene",model="projection",area=region,row,upper=projected$high[i],lower=projected$low[i])]
weights <- rbind(between,extremes,acquired,flanks,local)
weights <- cbind(weights,units[weights$row,!"row"])
fields <- c("family","model","area")
stopifnot(!anyDuplicated(weights,by=c(fields,"row")),all(weights$upper>=0 & weights$lower>=0),
     all(weights[,.(good=abs(sum(upper)-1)<1e-10 & abs(sum(lower)-1)<1e-10),by=fields]$good))
write_precise(weights,file.path(out,"mask_weights.tsv.gz"))

# 29v08.4  Difference of weighted fractions with whole-chromosome intervals ----
# Keep the enrolled chromosomes and normalize each arm inside
# every draw. A fraction is newly hidden bases divided by the
# original eligible width of the unit.
mask_difference <- function(d) {
  w <- as.matrix(d[,.(upper,lower)])
  draw <- resample_sides(d$chrom)
  total <- draw(w)
  stopifnot(min(total)>0)
  fractions <- as.vector(crossprod(w,d$hidden_fraction))
  resampled <- draw(w*d$hidden_fraction)/total
  delta <- resampled[,1L]-resampled[,2L]
  stopifnot(all(is.finite(delta)))
  ci <- as.numeric(quantile(delta,c(.025,.975)))
  data.table(n=nrow(d),positive=sum(rowSums(w)>0),upper_n=sum(w[,1L]>0),lower_n=sum(w[,2L]>0),
        ess_upper=1/sum(w[,1L]^2),ess_lower=1/sum(w[,2L]^2),upper=fractions[1L],lower=fractions[2L],
        difference=fractions[1L]-fractions[2L],chr_low=ci[1L],chr_high=ci[2L],
        chromosomes=uniqueN(d$chrom),draws=nrow(total),minimum_mass=min(total))
}
masked <- weights[,mask_difference(.SD),by=fields]
print(masked[model %in% c("holdout_base","primary_base","acquired","joint_loc"),
             .(model,n,difference,chr_low,chr_high,chromosomes)])
write_precise(masked[,!c("chromosomes","draws","minimum_mass")],file.path(out,"mask_weighted_hidden.tsv"))
write_precise(masked[,.(family,model,area,chromosomes,draws,minimum_mass)],file.path(out,"mask_draws.tsv"))
cat("Saved",nrow(masked),"reference comparisons and",nrow(weights),"enrolled records in",out,"\n")
