# From research/R in astra run python -B verification/rna/check_log_review.py
# Historical logs are inputs only. Verify the reviewed selection and links
# against the frozen source inventory and RNA study calculations.
from pathlib import Path
import csv
from hashlib import sha256
import re
from collections import Counter

v = Path('verification/rna')
record = Path('..')


def read_table(path):
    with path.open(encoding='utf-8') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


# Several shared studies have their own responsibilities in other chapters.
# Within those sources select only named RNA branch records.
studies = re.compile(r'^(?:investigations/(?:cell_identity|composition|counts|granule_dna|local_rna|long_genes|perturbation_rna|rna|state_mixture)|reviews/(?:age_transfer|audit_methylation|cell_identity|final|gst|histone_overlap|integrated|merged_genes|mixture_critique|rna|opus_audit/(?:atac_counts|chipseeker|crossmark_diffbind|diffbind_runs|genotype_sweep_chromatin|gst_runs|gst_scale|gst_young|meth_result4|meth_result5|norm_literature|seacr_adult|settle_ctrl3|snp_blocks)))/')
polycomb = re.compile(r'^investigations/polycomb/logs/(?:within_rna|marker_split_|marker_mass_initial|takei_(?:association|cell_sampling|cell_test|fraction_predictions|gene_fraction|genes_|granule_shared|median_predictions|paircheck|signal_qc|site_|stratified|tiles))')
shared_audits = re.compile(r'^reviews/opus_audit/(?:coverage_matrix/(?:verify/)?logs/(?:scope_checks_2|seacr_class_test|dev_peaks_fullline|seacr_3col_boundaries|seacr_class_verify)|astra_unreviewed/(?:verify/)?logs/(?:four_rna_L1|local_rna_L[12]|perturbation_(?:L1|variant|brd4_population)|v_(?:four_rna|local_rna|local_rna_split541|selection_vs_batch|small_checks)))\.log$')
central = re.compile(r'^logs/(?:adult_composition_support|atlas_|audit_eligibility_masks|audit_gst_|audit_joint_eligibility|build_atlas_parser|endpoint_audit|endpoint_followup|eomes_audit|eomes_bw_verified|granule_|histone_|integrated_|intron_|intronic_gradient|introns_|long_|marker_context|me1_merged_recheck|mixture_|nuclear_panel_ids|report_tables|review_background|rna_|split_external|verify_gst)')
external = {
    'logs/atlas_ages_paper.log', 'logs/atlas_lit.log', 'logs/granule_atac_lit.log',
    'logs/histone_sensitivity.log', 'logs/histone_variant_literature.log',
    'logs/long_record_links.log', 'logs/long_transcription_lit.log', 'logs/rna_links.log'
}


def in_scope(name):
    if name in external:
        return False
    if central.match(name):
        return name.endswith('.log') or name == 'logs/atlas_transfer_note.md'
    if name in {'reviews/opus_redteam/logs/count_all.log','reviews/opus_redteam/logs/mismatch_bins.log'}:
        return True
    if polycomb.match(name) or shared_audits.match(name):
        return True
    return bool(studies.match(name) and ('/logs/' in name or name.endswith(('.log', '.out', '.err', '.log.gz'))))


def check():
    files = {row['source']: row for row in read_table(Path('verification/reference_files.tsv')) if in_scope(row['source'])}
    reviewed = read_table(v / 'log_review.tsv')
    assigned = {(r['source'],r['section'],r['evidence']) for r in read_table(v / 'coverage.tsv')}
    names = [row['source'] for row in reviewed]
    assert len(names) == len(set(names))
    if set(names) != set(files):
        raise ValueError('Unassigned or extra sources', sorted(set(names) ^ set(files)))
    for row in reviewed:
        name = row['source']
        raw = (record / name).read_bytes()
        digest = sha256(raw).hexdigest()
        assert files[name]['sha256'] == digest == row['sha256'], name
        assert int(row['lines']) == len(raw.splitlines()), name
        assert all(row.values()), name
        assert (row['reference'],row['section'],row['evidence']) in assigned, name
        assert (record / row['reference']).is_file(), name
        assert Path(row['section']).exists() and Path(row['evidence']).exists(), name
    print('Reviewed',len(reviewed),'source files across',len({r['reference'] for r in reviewed}),'reference roles.')
    for label,count in sorted(Counter(row['record'] for row in reviewed).items()):
        print(label,count)


if __name__ == '__main__':
    check()
