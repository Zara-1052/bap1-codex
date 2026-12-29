// 20_fragments/bam_fields.cpp
// Format decoder for section 20b. Emit one row per alignment, including
// unmapped reads. Alignment endpoints use the CIGAR-aware htslib function.
// same_name says only whether two consecutive byte strings are identical.
// All pairing, selection, genomic assignments and counting happen in R.
#include <htslib/sam.h>
#include <cstdint>
#include <cstdio>
#include <string>
int main(int argc, char **argv) {
    if (argc != 2) return 2;
    auto file = sam_open(argv[1], "r");
    if (!file) return 3;
    auto hdr = sam_hdr_read(file);
    if (!hdr) return 4;
    auto record = bam_init1();
    std::string previous;
    int status = 0;
    while ((status = sam_read1(file, hdr, record)) >= 0) {
        auto &x = record->core;
        auto name = bam_get_qname(record);
        const int32_t fields[] = {x.tid, x.mtid, int32_t(x.pos), int32_t(x.mpos),
            int32_t(bam_endpos(record)), x.flag, x.qual, int32_t(x.isize), previous == name};
        if (std::fwrite(fields, sizeof(int32_t), 9, stdout) != 9) return 5;
        previous = name;
    }
    bam_destroy1(record);
    sam_hdr_destroy(hdr);
    if (status != -1 || sam_close(file) != 0) return 6;
    // A complete stream ends with a single negative marker outside the BAM ID range.
    const int32_t terminator = -2147483647;
    if (std::fwrite(&terminator, sizeof(int32_t), 1, stdout) != 1) return 7;
    return std::fclose(stdout) != 0;
}
