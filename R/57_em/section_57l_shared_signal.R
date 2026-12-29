# 57_em/section_57l_shared_signal.R
# After accounting for sequence, do independent pools still share a strand pattern?
# Unit: a common CpG observed in the male and female pairs in the test batch.
# Inputs: 57a paired data, 57c design and 56g flanking base models.
# Outputs: 57_em/tables/shared_support.tsv, shared_screens.tsv.gz, component_splits.tsv.gz,
# shared_moments.rds, shared_sites.rds and projection_blocks.rds.
# Working directory: research/R
# Rscript 57_em/section_57l_shared_signal.R

suppressPackageStartupMessages(library(dplyr))
source("57_em/strand_moments.R")
data <- em_panel()
panel <- data$panel
design <- readRDS(file.path(em_tables,"design.rds"))
basis <- readRDS("56_direction/tables/flank_models.rds")
chrom <- match(panel$chrom,autosomes)
coverage <- c(primary=3L,every1=1L,every5=5L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. In gain regions screened with adult batch 1, evaluate batch 2.
# The product is positive if male and female changes have the same sign.
# Averaging signed products reduces the contribution of independent noise.
screen <- "11"
gain <- screen_sites(panel,screen)$gain
i <- which(gain & data$min_depth>=coverage["primary"])
y <- em_outcomes(data,i,test_batch(screen))$T_minus
male_change <- y[,2]-y[,1]
female_change <- y[,4]-y[,3]
print(head(data.frame(panel[i,1:3],y,product=male_change*female_change)))
print(c(control=mean(y[,1]*y[,3]),mutant=mean(y[,2]*y[,4]),delta=mean(male_change*female_change)))

# 2. Repeat after removing the exact written motif and after adjusting
# for the six score contrasts. Compare direct products to the sums
# derived from the joint design and response cross-products.
check_direct <- function(x,y,ch,code,estimate) {
  means <- rowsum(y,code)/as.vector(table(code))
  word_mean <- means[match(code,as.integer(rownames(means))),]
  z <- list(raw=y,motif=sweep(word_mean,2,colMeans(y)),
            after_motif=y-word_mean,after_adjusted=lm.fit(x,y)$residuals)
  for (name in names(z)) {
    a <- z[[name]]
    checked <- c(mean(a[,1]*a[,3]),mean(a[,2]*a[,4]),mean((a[,2]-a[,1])*(a[,4]-a[,3])))
    stopifnot(max(abs(checked-estimate[[name]][1,c("C","M","delta")]))<1e-7)
  }
  for (k in c(3L,18L)) {
    keep <- ch!=k
    observed <- cross_sex(array(crossprod(y[keep,]),c(4L,4L,1L)),sum(keep))
    stopifnot(max(abs(observed-estimate$raw[k+1L,]))<1e-7)
  }
}
# Retain separate male and female coefficient changes. The 19 omitted
# slopes average the two sexes within this batch before storage.
term_table <- function(slopes,info) {
  records <- list()
  for (term in names(slopes)) {
    b <- slopes[[term]]
    control <- b[c(1,3),]
    mutant <- b[c(2,4),]
    by_group <- list(control=control,mutant=mutant,difference=mutant-control)
    for (effect in names(by_group)) {
      z <- by_group[[effect]]
      both <- colMeans(z)
      names(both) <- c("estimate",paste0("omit",1:19))
      records[[paste(term,effect)]] <- data.frame(info,term,effect,estimate=both[1],
         M=z[1,1],F=z[2,1],t(both[-1]),row.names=NULL)
    }
  }
  bind_rows(records)
}

# 3. Fit the same comparisons for strand direction, mean modification
# and log depth imbalance. Expand the coverage sensitivity only for
# the three age groups. No pairing across adult batches occurs here.
measure_screen <- function(screen) {
  batch <- test_batch(screen)
  masks <- screen_sites(panel,screen)
  support <- moments <- terms <- members <- blocks <- list()
  for (setting in names(coverage)) {
    groups <- if (setting=="primary") moment_groups else c("gain","stable","loss")
    for (group in groups) {
      key <- paste(group,setting)
      rows <- which(masks[[group]] & data$min_depth>=coverage[[setting]])
      members[[key]] <- rows
      x <- design[rows,]
      word <- panel$code[rows]
      ch <- chrom[rows]
      stopifnot(length(rows)>100L,!is.unsorted(ch))
      outcomes <- em_outcomes(data,rows,batch)
      info <- data.frame(screen,batch,group,coverage=setting)
      for (response in names(outcomes)) {
        y <- outcomes[[response]]
        by_chrom <- chrom_products(cbind(x,y),ch)
        v <- em_components(omit_products(by_chrom),y,ch,word)
        if (screen=="11" && key=="gain primary") check_direct(x,y,ch,word,v$moments)
        for (part in names(v$moments)) moments[[paste(key,response,part)]] <- v$moments[[part]]
        if (response!="T_minus") next
        support[[key]] <- data.frame(info,sites=length(rows),words=v$words,eligible=sum(masks[[group]]))
        terms[[key]] <- term_table(sequence_slopes(basis,word,ch,y),info)
        if (setting=="primary") blocks[[group]] <- by_chrom
      }
    }
  }
  cat(screen,length(moments),"products and",length(terms),"sets of strand models\n")
  list(support=bind_rows(support),moments=moments,terms=bind_rows(terms),members=members,blocks=blocks)
}
fits <- parallel::mclapply(age_screens,measure_screen,mc.cores=min(4L,workers))
names(fits) <- age_screens
bad <- which(!vapply(fits,is.list,TRUE))
if (length(bad)) stop(age_screens[bad[1]]," ",fits[[bad[1]]])

# 4. Save the full-data products alongside all omissions and the
# exact rows that contributed. The raw matrices also feed 57n.
moments <- lapply(fits,"[[","moments")
estimates <- bind_rows(lapply(age_screens,function(screen) {
  set <- moments[[screen]]
  keys <- do.call(rbind,strsplit(names(set)," ",fixed=TRUE))
  data.frame(screen,batch=test_batch(screen),group=keys[,1],coverage=keys[,2],
      response=keys[,3],component=keys[,4],do.call(rbind,lapply(set,function(z) z[1,])),row.names=NULL)
}))
print(subset(estimates,screen=="11" & group=="gain" & coverage=="primary" & response=="T_minus",
             select=c(component,C,M,shared,delta)))
write_precise(estimates,file.path(em_tables,"shared_screens.tsv.gz"))
write_precise(bind_rows(lapply(fits,"[[","support")),file.path(em_tables,"shared_support.tsv"))
write_precise(bind_rows(lapply(fits,"[[","terms")),file.path(em_tables,"component_splits.tsv.gz"))
saveRDS(moments,file.path(em_tables,"shared_moments.rds"))
saveRDS(lapply(fits,"[[","members"),file.path(em_tables,"shared_sites.rds"))
saveRDS(lapply(fits,"[[","blocks"),file.path(em_tables,"projection_blocks.rds"))
cat(nrow(estimates),"products saved in",em_tables,"\n")
