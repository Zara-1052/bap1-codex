// 25_ring1b/alignment_fields.cpp
// htslib decoder only. Emit every record with its optional mate-quality
// tag and soft-clipping flag. R chooses eligible reads and intervals.
#include <htslib/sam.h>
#include <cstdint>
#include <cstdio>
int main(int argc, char** argv) {
    if (argc != 2) return 2;
    samFile *fp = sam_open(argv[1], "r");
    if (!fp) return 3;
    auto header = sam_hdr_read(fp);
    auto read = bam_init1();
    if (!read || !header) return 4;
    int status;
    while ((status = sam_read1(fp,header,read)) >= 0) {
        auto &c = read->core;
        auto tag = bam_aux_get(read,"MQ");
        int32_t mate_quality = tag ? int32_t(bam_aux2i(tag)) : -1;
        auto cigar = bam_get_cigar(read);
        int32_t clipped = 0;
        for (unsigned i=0; i<c.n_cigar; ++i) {
            if (bam_cigar_op(cigar[i]) == BAM_CSOFT_CLIP) clipped = 1;
        }
        const int32_t x[] = {c.tid,c.mtid,int32_t(c.pos),int32_t(c.mpos),
            int32_t(bam_endpos(read)),c.flag,c.qual,int32_t(c.isize),mate_quality,clipped};
        if (std::fwrite(x,sizeof(int32_t),10,stdout)!=10) return 5;
    }
    bam_destroy1(read);
    sam_hdr_destroy(header);
    if (status!=-1 || sam_close(fp)!=0) return 6;
    const int32_t end = -2147483647;
    if (std::fwrite(&end,sizeof(int32_t),1,stdout)!=1) return 7;
    return std::fclose(stdout)!=0;
}
