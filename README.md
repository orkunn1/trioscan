# trioscan

Klinik trio ekzom/genom VCF dosyalarında (`PROBAND`, `MOTHER`, `FATHER`) Mendel kalıtım modellerini tarayan, aday hastalık varyantlarını önceliklendiren ve taşıyıcı / tekrar riski hesaplayan Python aracı.

## Neyi çözer?

Bir hastada ve anne-babasında yüzlerce/binlerce varyant çıktığında, yaygın polimorfizmleri ve kalıtıma uymayan çağrıları eleyip gerçekte hastalığı açıklayabilecek **de novo**, **otozomal resesif (homozigot veya *trans* bileşik heterozigot)**, **X'e bağlı** ve **otozomal dominant** adayları hızlıca ayıklamak için yazıldı.

Özellikle aynı gende iki nadir heterozigot varyant bulunduğunda ikisinin de aynı ebeveynden (*cis*) mi yoksa ayrı ebeveynlerden (*trans*) mi geldiğini kontrol ederek yanlış pozitif bileşik heterozigot çağrılarını eler.

## Kurulum

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[dev]"
```

## Kullanım

Örnek trio verisi üretip analiz et:

```bash
trioscan demo --output-dir .
trioscan analyze \
  --vcf sample_trio.vcf \
  --pedigree sample_pedigree.json \
  --output-dir results
```

Argümansız `python3 trioscan.py` çalıştırmak da demo analizini `results/` klasörüne yazar.

Hardy-Weinberg taşıyıcı sıklığı ve tekrar riski hesabı:

```bash
trioscan risk --mode AR --incidence 0.0001
```

Çıktılar: `candidates.csv`, `all_variants.csv`, `trio_report.md`, `inheritance_modes.png` ve `variant_prioritization.png`.

## Örnek grafikler

35 varyantlı örnek trio VCF (`ALDOB`, `PAH`, `SCN1A`, `DMD`, `CFTR` vb.) üzerindeki çıktılar:

![Kalıtım Modelleri](inheritance_modes.png)
![Varyant Önceliklendirme](variant_prioritization.png)

## Test

```bash
pytest -v
```

## Not

Yalnızca araştırma ve eğitim amaçlıdır; klinik tanı ve genetik danışmanlık için sertifikalı uzman değerlendirmesi gerekir.

## Lisans

MIT
