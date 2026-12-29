# 54_enzyme_controls/section_54e05_hairpin_controls.R
# Which half of a paired molecule carries the measured signal in the enzyme controls?
# Unit: a deposited paired read passing either three or ten matched bases on both sides.
# Inputs: Adam and Dukatz read tables and 54e04 sequence scores.
# Outputs: tables/hairpin/*.tsv, reads.rds and palindrome_changes.tsv.
# Working directory: research/R
# Rscript 54_enzyme_controls/section_54e05_hairpin_controls.R

suppressPackageStartupMessages(library(dplyr))
source("54_enzyme_controls/enzyme_inputs.R")
source("54_enzyme_controls/hairpin_calls.R")
manifest <- read.delim(file.path(study,"hairpin_files.tsv"))
paths <- file.path(source_data,"controls",manifest$local)
stopifnot(all(file.size(paths)==manifest$bytes),all(vapply(paths,sha,"")==manifest$sha256))
scores <- read_control("biochemical_scores.tsv.gz")
d1 <- read_control("dnmt1.tsv")
folder <- file.path(enzyme_tables,"hairpin")
dir.create(folder,showWarnings=FALSE)
records <- quality <- maintenance <- counts <- effects <- estimates <- corrected <- list()

# 1. The Adam assay uses the right target half. Compare to both
# possible orientations of the published HM rates, with or without
# a protected partner. Preserve the original fraction of calls.
for (path in paths[endsWith(paths,".tsv")]) {
  name <- tools::file_path_sans_ext(basename(path))
  reads <- readLines(path,warn=FALSE)
  decoded <- decode_hairpins(reads)
  records[[name]] <- decoded
  excluded <- decoded$excluded
  if (name!="adam_hm") stopifnot(!anyDuplicated(reads))
  for (n in c(10L,3L)) {
    d <- filter(decoded$kept,n_max>=n)
    wrong <- sum(excluded$wrong_boundary)
    quality[[length(quality)+1L]] <- data.frame(file=name,n_match=n,raw=length(reads),kept=nrow(d),
        bad_cg=sum(!excluded$wrong_boundary),ambiguous=sum(decoded$kept$n_max<n),
        left_C=sum(d$left),right_C=sum(d$right),wrong_boundaries=if (wrong) wrong else NA_integer_)
    if (name=="adam_hm") {
      for (case in c("all","partner_C")) {
        a <- if (case=="all") d else d[d$left==1,]
        hex <- reverse_word(substr(a$plus_word,2,7))
        id <- match(hex,hexamers)
        calls <- tabulate(id,256)
        amount <- tabulate(id[a$right==1],256)/calls
        stopifnot(min(calls)>0)
        h <- d1$HM
        maintenance[[length(maintenance)+1L]] <- data.frame(file=name,matched=n,case,n=nrow(a),
           frac_protected=mean(a$right),min_count=min(calls),mean_count=mean(calls),
           r_target=cor(amount,h),r_opposite=cor(amount,h[rc]),
           r_log_target=cor(amount,log(h)),r_log_opposite=cor(amount,log(h[rc])))
      }
      next
    }

    # 2. In the independent DNMT3A reactions fit left minus right.
    # Count the two discordant outcomes on actual paired observations.
    x <- score_matrix(d$plus_word,scores)
    response <- 100*(d$left-d$right)
    fit <- lm.fit(cbind(intercept=1,x),response)
    estimates[[length(estimates)+1L]] <- data.frame(file=name,n_match=n,n=nrow(d),
           as.list(fit$coefficients),A_only=unname(coef(lm(response~x[,"A"]))[2]))
    sets <- subsets(x)
    for (group in names(sets)) {
      classify <- function(i) {
        choose <- x[i,"A"]>0
        a <- ifelse(choose,d$left[i],d$right[i])
        b <- ifelse(choose,d$right[i],d$left[i])
        better <- sum(a>b)
        worse <- sum(a<b)
        data.frame(file=name,n_match=n,group,n=length(a),first_only=better,other_only=worse,
          both=sum(a==1 & b==1),neither=sum(a==0 & b==0),gap_pp=100*(better-worse)/length(a),
          fraction_first_if_discordant=better/(better+worse))
      }
      # Historically any nonzero score, even floating point noise
      # at a self-complement, was directional. One such word cannot
      # distinguish the two sides. Remove exact sequence ties separately.
      original <- sets[[group]] & x[,"A"]!=0
      tied <- d$plus_word==reverse_word(d$plus_word)
      effects[[length(effects)+1L]] <- classify(original)
      corrected[[length(corrected)+1L]] <- classify(original & !tied)
    }
    # 3. Count each word in the orientation of the measured half.
    for (side in c("left","right")) for (size in c(6L,8L)) {
      word <- if (side=="left") d$plus_word else reverse_word(d$plus_word)
      if (size==6L) word <- substr(word,2,7)
      counts[[length(counts)+1L]] <- data.frame(context=word,y=d[[side]]) %>%
         group_by(context) %>% summarize(protected=sum(y),calls=n(),.groups="drop") %>%
         mutate(file=name,n_match=n,side=side,bases=size)
    }
  }
}
summary <- bind_rows(counts)
transfer <- summary %>% group_by(file,n_match,side,bases) %>% group_modify(function(x,key) {
  forward <- setNames(scores$plus_A,scores$plus_word)
  if (key$bases==6L) forward <- tapply(forward,substr(names(forward),2,7),mean)
  observed <- x$protected/x$calls
  data.frame(words=nrow(x),min_depth=min(x$calls),r_target=cor(observed,forward[x$context]),
             r_opposite=cor(observed,forward[reverse_word(x$context)]))
}) %>% ungroup()
historical <- bind_rows(effects)
revised <- bind_rows(corrected)
changes <- revised %>% mutate(removed=historical$n-n,gap_change_pp=gap_pp-historical$gap_pp,
                       discordance_change=fraction_first_if_discordant-historical$fraction_first_if_discordant)
print(bind_rows(quality))
print(filter(changes,removed>0))
outputs <- list(quality=bind_rows(quality),DNMT1=bind_rows(maintenance),DNMT3A=historical,
                fits=bind_rows(estimates),contexts=summary,transfer=transfer,palindrome_changes=changes)
saveRDS(records,file.path(folder,"reads.rds"))
for (key in names(outputs)) write_precise(outputs[[key]],file.path(folder,paste0(key,".tsv")))
cat("Saved paired-read estimates in",folder,"\n")
