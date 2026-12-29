# 55_pool_review/section_55pr02_binned_contrasts.R
# When both ages can exchange their DNA labels, where does the observed contrast rank?
# Unit: a whole control-mutant column pair within sex and P12 suffix or adult batch.
# Inputs: 55pr01 full 500 bp grid with fixed chromatin nominations.
# Outputs: binned/*.rds, tables/binned_swaps.tsv.gz and example_bins.tsv.gz.
# Working directory: research/R
# Rscript 55_pool_review/section_55pr02_binned_contrasts.R

source("55_pool_review/pool_assignments.R")
dir.create("55_pool_review/binned",showWarnings=FALSE)
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
grid <- read_grid()
# 1. Only fixed chromatin groups can enter this comparison. Restrict
# before screening here because the four-state bin weights use no
# observations outside the two disjoint groups.
rows <- which(grid$disjoint)
case <- as.integer(grid$kr[rows])
position <- grid[rows,c("chrom","start")]
m <- dna_states(grid[rows,])
rm(grid)
tested <- expand.grid(adult=1:2,P12=1:2)

# 2. Choose the four discovery labels first. One measurement per sex
# at each age is temporarily called control. Recompute gain and match
# both mean totals in ten-point bins and both H means in five-point bins.
compare_screen <- function(j) {
  e <- tested$P12[j]
  a <- tested$adult[j]
  early <- slots(e)
  late <- slots(a)
  output <- list()
  for (flags in rownames(bit_matrix)) {
    screen <- c(early,late+8L)+4L*bit_matrix[flags,]
    tc <- m$total[,screen]
    hc <- m$hmc[,screen]
    states <- cbind(young=rowMeans(tc[,1:2]),adult=rowMeans(tc[,3:4]),
                    young_H=rowMeans(hc[,1:2]),adult_H=rowMeans(hc[,3:4]))
    i <- which(states[,"adult"]-states[,"young"]>=20)
    selected <- lapply(m,function(x) x[i,])
    arm <- case[i]
    cells <- chemistry_bins(states[i,])
    n <- matrix(tabulate(2L*(cells-1L)+arm+1L,2L*max(cells)),ncol=2,byrow=TRUE)
    mass <- pmin(n[,1],n[,2])[cells]/n[cbind(cells,arm+1L)]
    weights <- cbind(Ac=mass*(arm==0L),KR=mass*(arm==1L))
    stopifnot(min(colSums(weights))>0)
    weights <- sweep(weights,2,colSums(weights),"/")
    file <- sprintf("55_pool_review/binned/bin_%d%d_%s.rds",e,a,flags)
    saveRDS(list(rows=rows[i],arm=arm,cells=cells,mass=mass,discovery=unname(screen)),file)
    if (e==1L && a==1L && flags=="0000") {
      example <- data.frame(position[i,],arm=arms[arm+1L],states[i,],cells,mass,
           weight=rowSums(weights),supported=mass>0)
      write_precise(example,file.path(pool_tables,"example_bins.tsv.gz"))
    }

    # 3. All sixteen assignments of the four other pairs use this
    # same screen. Their measured responses change. The tested sex
    # contributes no screening member of its own pair at either age.
    for (alt in rownames(bit_matrix)) {
      y <- b <- integer(4L)
      y[early] <- bit_matrix[flags,1:2]
      b[late] <- bit_matrix[flags,3:4]
      y[slots(3L-e)] <- bit_matrix[alt,1:2]
      b[slots(3L-a)] <- bit_matrix[alt,3:4]
      young <- by_pair("P12",y)[slots(3L-e),]
      adult <- by_pair("adult",b)[slots(3L-a),]
      stopifnot(!any(screen %in% c(young,adult)))
      for (label in arms) for (sex in 1:2) {
        effect <- measure_contrast(selected,young[sex,],adult[sex,],weights[,label])
        output[[length(output)+1L]] <- data.frame(early_bits=bit_word(y),adult_bits=bit_word(b),
                       P12=e,adult=a,test_sex=c("F","M")[sex],n=length(i),arm=label,effect)
      }
    }
  }
  cat("Screen",e,a,"retains",length(output),"arm comparisons\n")
  dplyr::bind_rows(output)
}
parts <- parallel::mclapply(1:4,compare_screen,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop("Screen ",bad[1]," ",parts[[bad[1]]])
swaps <- dplyr::bind_rows(parts)
observed <- subset(swaps,early_bits=="0000" & adult_bits=="0000")
print(observed)
stopifnot(nrow(swaps)==256L*4L*4L,all(table(swaps$early_bits,swaps$adult_bits,swaps$arm)==8L))
write_precise(swaps,file.path(pool_tables,"binned_swaps.tsv.gz"))
cat("Saved",nrow(swaps),"whole-pool comparisons in",pool_tables,"\n")
