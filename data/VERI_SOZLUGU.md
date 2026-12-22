# Veri sözlüğü
- BLAST CSV: query, accession, identity %, alignment length, mismatch, gap openings, qstart, qend, sstart, send, E, bit score, tanımsız son sütun (kapsam olarak kullanılmaz). Kapsam: (|qend-qstart|+1)/393 × 100.
- FASTA: accession, açıklama, organizma; sequence_length amino asit sayısı.
- BLAST_filtre_kontrol.csv: database, accession, species, family, sequence_length, identity_pct, alignment_length, query_start/end, query_span_pct, evalue, bitscore, unlabelled_field_13, partial_suspected, filter_reason, header, decision.
- TP53_taksonomik_metadata.csv: bunlara taxonomic_group eklenir; 26 organizma.
- TP53_korunmusluk_393.csv: position 1-393, reference_aa; yöntem/alt küme + column, n, gap_or_unknown_pct, entropy_bits, conservation, reference_identity_pct, observed.
- TP53_korunmusluk_mutasyon_393.csv: pozisyon, iki yöntem korunmuşluğu, entropi ve boşluk oranı; missense_row_count, unique_patient_position_count, unique_patient_variant_count, hotspot_requested.
- TP53_NCI_cBioPortal_393.csv: NCI_missense_rows, NCI_unique_individual_position ve kaynak başına olay yüzdesi. Yüzde prevalans değildir.
- Spearman tabloları: yöntem, alt küme, ölçüt, n, rho, pvalue.
- NCI girdi: Effect, Exclude_analysis, Sample_source, Codon_number, WT_AA, Mutant_AA, Individual_ID; cBioPortal: Gene, Study of Origin, Mutation Type, Protein Change, Sample ID. Diğer klinik sütunlar analiz edilmez.
