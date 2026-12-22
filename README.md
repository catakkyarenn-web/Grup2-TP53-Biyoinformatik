# Grup 2 — TP53 evrimsel korunmuşluk ve kanser mutasyonları

MBG403 Biyoinformatik, 2026–2027 güz. İnsan P04637 sorgusu, 26 organizma, 393 protein pozisyonu. Kaynaklar: UniProt, NCBI BLAST, cBioPortal TCGA PanCancer Atlas, NCI R21. Veri indirme 22.12.2026.

## Yeniden üretim
1. Orijinal cBioPortal `table 2.tsv` ve NCI `TumorVariantDownload_r21.csv` dosyalarını `data/mutasyon/` altına koyun. Bunlar klinik sütunlar içerdiği için arşivde ve genel GitHub deposunda yoktur. Kendi yerel/özel ortamınızda kullanın; paylaşım koşullarını doğrulayın.
2. `pip install -r requirements.txt`
3. Sırayla `python betikler/01_blast_msa.py` ... `python betikler/05_nci.py` çalıştırın. Alternatif: Colab notebook'unu açın ve belirtilen zip + iki ham dosyayı yükleyin.
4. results/ çıktılarını kontrol edin. E eşiği 1e-10 olarak nihai betiğe işlendi; ilk geçici eşikten kalan sayı değişmedi.
5. Ham verilerde değişiklik yapmayın. Gerçek katkı ve toplantı kayıtlarını grupça doğrulayıp tamamlayın.

## Kaynak verilerine erişim
- UniProt: https://www.uniprot.org/uniprotkb/P04637/entry
- BLAST: https://blast.ncbi.nlm.nih.gov/Blast.cgi?PAGE=Proteins — RefSeq Select ve Swiss-Prot; blastp; kullanıcı beyanı: 500 hedef, E 0.001. RID ve yayın sürümleri doğrulanamadı.
- cBioPortal: https://www.cbioportal.org/ — TCGA PanCancer Atlas Studies, Query By Gene TP53, Mutations; 32 çalışma seçimi; Mutations tablosunun TSV dışa aktarımı.
- NCI: https://tp53.cancer.gov/get_tp53data — Tumor variants in human tumor samples (data file), R21.

## Bilimsel sınırlamalar
26 tür (hedef 30–60); RefSeq Select kullanıldı; iki mevcut 31 dizilik MSA'dan 26 alt küme seçildi, yeniden hizalanmadı; Jalview yerine Python görseli; aday ortoloji ve fragment etiketleri doğrulanmadı; klinik kaynaklar örtüşebilir. Olay sayıları hasta prevalansı değildir. Bütün üyeler kendi kodunu açıklayabilmelidir.
