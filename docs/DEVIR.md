# Devir notu (Alperen için)

17 Aralık 2026. Ayrıntılı sonuçlar: [durum raporu](https://github.com/MicheleCedolin/CCVRP/blob/heuristics-engine/docs/rapor_2026-12-17.md).

## Bağlantılar

| Ne | Nerede |
|---|---|
| Depo | [https://github.com/MicheleCedolin/CCVRP](https://github.com/MicheleCedolin/CCVRP) |
| Kod dalı | [`heuristics-engine`](https://github.com/MicheleCedolin/CCVRP/tree/heuristics-engine) (ana dal `main` yalnızca veri içeriyor; birleştirme yapılmadı) |
| Deney sonuçları | [`ci-results`](https://github.com/MicheleCedolin/CCVRP/tree/ci-results/results) dalı |
| GitHub Actions koşuları | [https://github.com/MicheleCedolin/CCVRP/actions](https://github.com/MicheleCedolin/CCVRP/actions) |
| Çalışan kesin çözücü koşusu | [61–100 müşteri, 29 örnek](https://github.com/MicheleCedolin/CCVRP/actions/runs/49975058738) |
| Senin prototipin (değiştirilmedi) | [`src/ccvrp_mixed_fleet_bp.py`](https://github.com/MicheleCedolin/CCVRP/blob/heuristics-engine/src/ccvrp_mixed_fleet_bp.py) |
| Karma filo kataloğu (referans değerleriyle) | [`data/mixed/instances_mixed.csv`](https://github.com/MicheleCedolin/CCVRP/blob/heuristics-engine/data/mixed/instances_mixed.csv) |
| Kataloğu üreten betik, filo kuralı | [`scripts/build_mixed_instances.py`](https://github.com/MicheleCedolin/CCVRP/blob/heuristics-engine/scripts/build_mixed_instances.py) |
| C++ fiyatlandırma (temel + ng-rota) | [`cpp/pricer.cpp`](https://github.com/MicheleCedolin/CCVRP/blob/heuristics-engine/cpp/pricer.cpp), [`src/ccvrp/fast_pricer.py`](https://github.com/MicheleCedolin/CCVRP/blob/heuristics-engine/src/ccvrp/fast_pricer.py) |
| Kesin çözücü sürücüsü (sıcak başlangıç) | [`scripts/solve_mixed_exact.py`](https://github.com/MicheleCedolin/CCVRP/blob/heuristics-engine/scripts/solve_mixed_exact.py) |
| C++ sezgiseller | [`cpp/sisr.cpp`](https://github.com/MicheleCedolin/CCVRP/blob/heuristics-engine/cpp/sisr.cpp), [`cpp/alns.cpp`](https://github.com/MicheleCedolin/CCVRP/blob/heuristics-engine/cpp/alns.cpp), [`cpp/ccvrp.cpp`](https://github.com/MicheleCedolin/CCVRP/blob/heuristics-engine/cpp/ccvrp.cpp), [`cpp/core.hpp`](https://github.com/MicheleCedolin/CCVRP/blob/heuristics-engine/cpp/core.hpp) |
| Karma filo çözüm denetleyicisi | [`src/ccvrp/mixed.py`](https://github.com/MicheleCedolin/CCVRP/blob/heuristics-engine/src/ccvrp/mixed.py) |
| Deney tanımları | [`experiments/current.json`](https://github.com/MicheleCedolin/CCVRP/blob/heuristics-engine/experiments/current.json) (sezgisel), [`experiments/exact.json`](https://github.com/MicheleCedolin/CCVRP/blob/heuristics-engine/experiments/exact.json) (kesin) |
| İş akışları | [`experiments.yml`](https://github.com/MicheleCedolin/CCVRP/blob/heuristics-engine/.github/workflows/experiments.yml), [`exact.yml`](https://github.com/MicheleCedolin/CCVRP/blob/heuristics-engine/.github/workflows/exact.yml) |
| Sonuçlar: karma filo, 5 yöntem | [`results/mixed_cpp5`](https://github.com/MicheleCedolin/CCVRP/tree/ci-results/results/mixed_cpp5) |
| Sonuçlar: temel CCVRP, 5 yöntem | [`results/ccvrp_cpp5`](https://github.com/MicheleCedolin/CCVRP/tree/ci-results/results/ccvrp_cpp5) |
| Sonuçlar: kesin çözücü süreleri | [`mixed_exact_long`](https://github.com/MicheleCedolin/CCVRP/tree/ci-results/results/mixed_exact_long), [`mixed_exact_long60`](https://github.com/MicheleCedolin/CCVRP/tree/ci-results/results/mixed_exact_long60), yerel koşular [`results/mixed_exact`](https://github.com/MicheleCedolin/CCVRP/tree/heuristics-engine/results/mixed_exact) |
| Yeni en iyi çözüm adayı (p08) | [`results/new_best`](https://github.com/MicheleCedolin/CCVRP/tree/heuristics-engine/results/new_best) |
| Genel kullanım | [README](https://github.com/MicheleCedolin/CCVRP/blob/heuristics-engine/README.md) |

## Kurulum

```
git clone https://github.com/MicheleCedolin/CCVRP.git && cd CCVRP && git checkout heuristics-engine
python -m venv .venv && .venv/Scripts/pip install numpy scipy            # Linux/macOS: .venv/bin/pip
mkdir -p cpp/build
g++ -O2 -std=c++17 -o cpp/build/sisr  cpp/sisr.cpp
g++ -O2 -std=c++17 -o cpp/build/alns  cpp/alns.cpp
g++ -O2 -std=c++17 -o cpp/build/ccvrp cpp/ccvrp.cpp
g++ -O2 -std=c++17 -shared -static -o cpp/build/pricer.dll cpp/pricer.cpp   # Linux: -shared -fPIC -o cpp/build/libpricer.so
```

Gerekenler: Node 22+, Python 3.12, g++ (C++17).

## Kontroller (hepsi geçmeli)

```
node tests/engine_ccvrp.cjs                 # 15 passed
node tests/cpp_methods.cjs                  # 54 same, 0 different
.venv/Scripts/python tests/pricer_cpp.py    # C++ fiyatlandırma = senin Pricer.price
.venv/Scripts/python tests/pricer_ng.py     # ng-rota ile optimum değişmiyor
```

## Sık kullanılan komutlar

```
# sezgiseller, karma filo, yerelde
node scripts/run_benchmark.cjs --objective mixed --instances P-n23-k8@AB1 --methods sisr-cpp,alns-cpp,vns-f-cpp,brkga-f-cpp,de-f-cpp --seconds 3 --seeds 5 --out results/x
python scripts/check_results.py results/x --mixed

# kesin çözücü, sezgisel çözümle başlatarak (results/x/best altındaki çözümler)
.venv/Scripts/python scripts/solve_mixed_exact.py --instances P-n23-k8 --time-limit 600 --warm results/x
#   --ng 0        senin özgün (elementer) fiyatlandırman, C++ ile
#   --pricer python   tamamen senin Python kodun
```

GitHub'da çalıştırmak için `experiments/current.json` (sezgisel) ya da `experiments/exact.json` (kesin) dosyasını değiştirip
`heuristics-engine` dalına push etmek yeterli; sonuç `ci-results` dalına yazılır. Kesin koşuda bir iş en çok 6 saat sürebilir,
bu yüzden `time_limit` en fazla 20000.

## Devraldığında bekleyen işler

1. **Çalışan koşu** (61–100 müşteri): en geç 17 Aralık ~15:40 UTC'de biter. Sonra:
   `git fetch origin ci-results && python scripts/merge_exact_ci.py mixed_exact_long100`, ardından kataloğu commit et.
2. **Filo kuralı AB1'i onayla ya da değiştir** ([`build_mixed_instances.py`](https://github.com/MicheleCedolin/CCVRP/blob/heuristics-engine/scripts/build_mixed_instances.py)). Değişirse:
   kataloğu yeniden üret, `mixed_cpp5` ve kesin koşuları tekrarla.
3. **Kapanmayan 4 örnek** (F-n45-k4, B-n50-k7, B-n39-k5, B-n52-k7): alt sınırı güçlendirmek gerekiyor.
4. Temel CCVRP koşusunu P-n55-k15 düzeltmesinden sonra yenile (`experiments/current.json`: objective ccvrp, plan full).
5. `p08` için 2024 sonrası literatürü kontrol et.

## Fiyatlandırmada yaptığım değişiklikler (senin yöntemine dokunan kısım)

- **Dosyan aynı.** `BranchAndPrice.pricer` nesnesi dışarıdan `FastPricer` ile değiştiriliyor; arayüz aynı
  (`price(k, pi, sigma_k, forbidden, banned_mask, exact, max_cols, deadline)`).
- **C++ fiyatlandırma** senin etiketleme döngünün birebir karşılığı: aynı etiket sırası, aynı baskınlık testleri.
- **ng-rota** yalnızca `exact=True` çağrılarında devrede. Etiket, ziyaret edilenlerin yalnızca komşuluk içinde kalanlarını tutar;
  baskınlık: indirgenmiş maliyet, zaman, yük küçük-eşit ve bellek kümesi alt küme. Sütunlar müşteri tekrarı içerebilir; ana
  problemde katsayı ziyaret sayısıdır (senin `csr_matrix` kurulumun bunu zaten topluyor), tam sayılı çözümde böyle sütun
  kullanılamaz. Lagrange sınırı geçerli kalır (daha zayıf olabilir; denediğimiz örneklerde kök sınır değişmedi).
- Dallanma ve tam sayılılık testi senin kodunda, değişmedi.

## Depoda olmayanlar

Literatür taraması, makale taslağı (`manuscript/`) ve literatür PDF'leri telif ve karar gereği depoda değil; Michele'den
ayrıca alınmalı.
