# 90_genotype/section_90l_cre_reads.R
# Is the Cre signal in the adult control reproducible across mates and probes?
# Unit  individual RNA read, sequencing spot and distinct aligned fragment
# Inputs  90j candidate records, 90h Cre reading frame and 90k input totals
# Outputs  90_genotype/tables/cre_{by_mate,placement,fragments,libraries,shared}.tsv
# Working directory  research/R. Rscript 90_genotype/section_90l_cre_reads.R

source("90_genotype/rna_words.R")
out <- "90_genotype/tables"
candidates <- fread(file.path(out,"rna_candidates.tsv.gz"))[startsWith(library,"RNAseqLate")]
input <- fread(file.path(out,"star_junctions.tsv"))
orf <- readLines(file.path(out,"probes/cre_orf.fa"))[2]
focus <- "RNAseqLateCtrl6"
k <- 22L

# 90l.1  Compare probes at the read and mate levels -------------------------
# Position-specific Illumina headers allow a duplicate-sequence count,
# a distinct-spot count and a comparison across flow cells.
inst <- tstrsplit(sub(" .*","",sub("^[^ ]+ ","",candidates$header)),":",fixed=TRUE)
candidates[,`:=`(flowcell=inst[[3]],lane=as.integer(inst[[4]]),tile=as.integer(inst[[5]]),
                 x=as.integer(inst[[6]]),y=as.integer(inst[[7]]))]
by_mate <- candidates[,.(raw25=sum(cre25),distinct25=uniqueN(seq[cre25]),raw22=sum(cre22),
                       distinct22=uniqueN(seq[cre22]),flowcell=unique(flowcell),lane=unique(lane)),by=.(library,mate)]
stopifnot(!anyDuplicated(by_mate,by=c("library","mate")))
print(by_mate[raw25!=raw22 | library==focus])
write_precise(by_mate,file.path(out,"cre_by_mate.tsv"))

# 90l.2  Locate each short-probe hit in both orientations -----------------
# Match an exact word at every offset. On the first orientation with any
# hits, use the modal difference between ORF and read coordinates, breaking
# ties by encounter order. Clip the result at the two ORF termini.
reference <- words(orf,k)
stopifnot(!anyDuplicated(reference))
position <- function(sequence) {
    directed <- c("+"=sequence,"-"=reverse_complement(sequence))
    for (strand in names(directed)) {
        s <- directed[[strand]]
        starts <- words(s,k)
        delta <- match(starts,reference)-seq_along(starts)
        delta <- delta[!is.na(delta)]
        if (!length(delta)) next
        options <- unique(delta)
        offset <- options[which.max(tabulate(match(delta,options),nbins=length(options)))]
        return(list(ori=strand,orf_start=max(0L,offset),orf_end=min(nchar(orf),offset+nchar(s)),
               left_extra=if (offset<0) substr(s,1L,-offset) else "",
               right_extra=if (offset+nchar(s)>nchar(orf)) substring(s,nchar(orf)-offset+1L) else ""))
    }
    list(ori=NA_character_,orf_start=-1L,orf_end=-1L,left_extra="",right_extra="")
}
align <- candidates[cre22==TRUE]
placement <- cbind(align,rbindlist(lapply(align$seq,position)))
print(placement[library==focus,.(spot,mate,ori,orf_start,orf_end)][1:5])
write_precise(placement,file.path(out,"cre_placement.tsv"))

# 90l.3  Count distinct fragments using paired endpoint patterns -----------
# A pair with both reads matching the marker is one spot. Repeated spot
# patterns may be PCR duplicates or independent identical molecules.
setorder(placement,library,spot,mate)
stopifnot(!anyDuplicated(placement,by=c("library","spot","mate")))
fragments <- placement[,.(pattern=paste(mate,orf_start,orf_end,sep="-",collapse=";"),
                         mates=.N,tile=tile[1],flowcell=flowcell[1],lane=lane[1]),by=.(library,spot)]
fragments[,copies:=.N,by=.(library,pattern)]
distinct <- fragments[,.(spots=.N,distinct_frag=uniqueN(pattern)),by=library]
read_summary <- placement[,.(reads=.N,R1_sense=sum(mate==1L & ori=="+"),R1_anti=sum(mate==1L & ori=="-"),
       R2_sense=sum(mate==2L & ori=="+"),R2_anti=sum(mate==2L & ori=="-"),unplaced=sum(is.na(ori)),
       tiles=uniqueN(tile),first=min(orf_start),last=max(orf_end),
       reads_with_5prime_extra=sum(nzchar(left_extra)),reads_with_3prime_extra=sum(nzchar(right_extra))),by=library]
summary <- by_mate[,.(raw=sum(raw25),distinct=sum(distinct25),flowcell=unique(flowcell),lane=unique(lane)),by=library]
summary <- merge(summary,distinct,by="library",all.x=TRUE)
summary <- merge(summary,read_summary,by="library",all.x=TRUE)
zero_columns <- setdiff(names(summary),c("library","flowcell","lane","first","last"))
setnafill(summary,fill=0L,cols=zero_columns)
summary[input,on="library",input_pairs:=i.input_pairs]
summary[,distinct_per_million:=distinct_frag/input_pairs*1e6]
summary[,ctrl6_relative:=distinct_per_million[library==focus]/fifelse(distinct_frag==0,NA_real_,distinct_per_million)]
print(summary[,.(library,raw,distinct,reads,spots,distinct_frag,distinct_per_million,ctrl6_relative)])
write_precise(fragments,file.path(out,"cre_fragments.tsv"))
write_precise(summary,file.path(out,"cre_libraries.tsv"))

# 90l.4  Compare the transcribed context across libraries -----------------
# Preserve the verifier's minimum extension of eight bases. For each
# sequence extending beyond the coding region, compare the overlap with
# the longest extension in the control, adjacent ends aligned.
extra <- rbind(placement[nchar(left_extra)>=8,.(library,spot,mate,side="upstream",bases=left_extra)],
               placement[nchar(right_extra)>=8,.(library,spot,mate,side="downstream",bases=right_extra)])
extra[,length:=nchar(bases)]
compare_context <- function(seq,reference,side) {
    n <- min(nchar(seq),nchar(reference))
    bases <- function(x) strsplit(x,"",fixed=TRUE)[[1]]
    align <- if (side=="upstream") tail else head
    sum(align(bases(seq),n)!=align(bases(reference),n))
}
extra[,mismatches_to_ctrl6:={
    control <- bases[library==focus]
    longest <- control[which.max(nchar(control))]
    vapply(bases,compare_context,1L,reference=longest,side=side[1])
},by=side]
print(extra[,.(library,side,length,mismatches_to_ctrl6)])
# Shared sequences are an additional clue to cross-talk. For a match on
# one mate, 90l2 inspects the opposite mate without requiring marker hits.
shared <- placement[,.(libraries=uniqueN(library)),by=seq][libraries>1]
shared <- placement[shared,on="seq"]
write_precise(extra,file.path(out,"cre_context.tsv"))
write_precise(shared,file.path(out,"cre_shared.tsv"))
cat("Saved marker measurements and",nrow(shared),"shared records in",out,"\n")
